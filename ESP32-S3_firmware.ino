#include <Wire.h>
#include <Adafruit_BME280.h>
#include "driver/mcpwm_prelude.h"
#include "driver/pulse_cnt.h"
#include "esp_timer.h"

// Pin tanımları (ESP32-S3)
#define I2C_SDA_PIN   8
#define I2C_SCL_PIN   9
#define MCPWM_OUT_PIN 10
#define PCNT_IN_PIN   11

// Reaktör sabitleri
constexpr double L_CHAMBER_M = 0.180;
constexpr double F0_TARGET   = 40000.0;
constexpr uint32_t MCPWM_RES_HZ = 40000000; // 40 MHz timer -> 40 kHz'de ~1000 tick

Adafruit_BME280 bme;
mcpwm_timer_handle_t mcpwm_timer = nullptr;
mcpwm_cmpr_handle_t  mcpwm_cmpr  = nullptr;
pcnt_unit_handle_t   pcnt_unit   = nullptr;

struct SharedState {
  double T_c;
  double P_pa;
  double RH_pct;
  double c_ms;
  int    mode_n;
  double f_cmd_hz;
  double f_meas_hz;
  uint32_t core1_latency_us;
};

volatile SharedState state = {20.0, 101325.0, 50.0, 343.2, 42, 40040.0, 0.0, 0};
SemaphoreHandle_t stateMutex;

double computeSpeedOfSound(double T, double P, double RH) {
  double c_dry = 331.3 * sqrt(1.0 + T / 273.15);
  double P_sat = 610.94 * exp((17.625 * T) / (T + 243.04));
  double x_v   = (RH / 100.0) * (P_sat / P);
  return c_dry * (1.0 + 0.16 * x_v);
}

void setupMCPWM() {
  mcpwm_timer_config_t timer_cfg = {};
  timer_cfg.group_id = 0;
  timer_cfg.clk_src = MCPWM_TIMER_CLK_SRC_DEFAULT;
  timer_cfg.resolution_hz = MCPWM_RES_HZ;
  timer_cfg.count_mode = MCPWM_TIMER_COUNT_MODE_UP;
  timer_cfg.period_ticks = 1000; // 40 kHz başlangıç
  ESP_ERROR_CHECK(mcpwm_new_timer(&timer_cfg, &mcpwm_timer));

  mcpwm_oper_handle_t oper = nullptr;
  mcpwm_operator_config_t oper_cfg = { .group_id = 0 };
  ESP_ERROR_CHECK(mcpwm_new_operator(&oper_cfg, &oper));
  ESP_ERROR_CHECK(mcpwm_operator_connect_timer(oper, mcpwm_timer));

  mcpwm_comparator_config_t cmpr_cfg = {};
  cmpr_cfg.flags.update_cmp_on_tez = true;
  ESP_ERROR_CHECK(mcpwm_new_comparator(oper, &cmpr_cfg, &mcpwm_cmpr));

  mcpwm_gen_handle_t gen = nullptr;
  mcpwm_generator_config_t gen_cfg = { .gen_gpio_num = MCPWM_OUT_PIN };
  ESP_ERROR_CHECK(mcpwm_new_generator(oper, &gen_cfg, &gen));

  ESP_ERROR_CHECK(mcpwm_comparator_set_compare_value(mcpwm_cmpr, 500));
  ESP_ERROR_CHECK(mcpwm_generator_set_action_on_timer_event(
      gen, MCPWM_GEN_TIMER_EVENT_ACTION(MCPWM_TIMER_DIRECTION_UP, MCPWM_TIMER_EVENT_EMPTY, MCPWM_GEN_ACTION_HIGH)));
  ESP_ERROR_CHECK(mcpwm_generator_set_action_on_compare_event(
      gen, MCPWM_GEN_COMPARE_EVENT_ACTION(MCPWM_TIMER_DIRECTION_UP, mcpwm_cmpr, MCPWM_GEN_ACTION_LOW)));

  ESP_ERROR_CHECK(mcpwm_timer_enable(mcpwm_timer));
  ESP_ERROR_CHECK(mcpwm_timer_start_stop(mcpwm_timer, MCPWM_TIMER_START_NO_STOP));
}

void setupPCNT() {
  pcnt_unit_config_t unit_cfg = {};
  unit_cfg.low_limit = -1;
  unit_cfg.high_limit = 32767;
  ESP_ERROR_CHECK(pcnt_new_unit(&unit_cfg, &pcnt_unit));

  pcnt_chan_config_t chan_cfg = {};
  chan_cfg.edge_gpio_num = PCNT_IN_PIN;
  chan_cfg.level_gpio_num = -1;
  pcnt_channel_handle_t pcnt_chan = nullptr;
  ESP_ERROR_CHECK(pcnt_new_channel(pcnt_unit, &chan_cfg, &pcnt_chan));

  ESP_ERROR_CHECK(pcnt_channel_set_edge_action(
      pcnt_chan, PCNT_CHANNEL_EDGE_ACTION_INCREASE, PCNT_CHANNEL_EDGE_ACTION_HOLD));
  ESP_ERROR_CHECK(pcnt_unit_enable(pcnt_unit));
  ESP_ERROR_CHECK(pcnt_unit_clear_count(pcnt_unit));
  ESP_ERROR_CHECK(pcnt_unit_start(pcnt_unit));
}

// Core 1: Deterministik MCPWM güncelleme ve PCNT ölçümü
void core1ControlTask(void *pv) {
  double last_f = 0.0;
  for (;;) {
    double f_cmd;
    xSemaphoreTake(stateMutex, portMAX_DELAY);
    f_cmd = state.f_cmd_hz;
    xSemaphoreGive(stateMutex);

    int64_t t_upd_start = esp_timer_get_time();
    if (fabs(f_cmd - last_f) > 1.0) {
      uint32_t period_ticks = (uint32_t)llround((double)MCPWM_RES_HZ / f_cmd);
      mcpwm_timer_set_period(mcpwm_timer, period_ticks);
      mcpwm_comparator_set_compare_value(mcpwm_cmpr, period_ticks / 2);
      last_f = f_cmd;
    }
    uint32_t upd_us = (uint32_t)(esp_timer_get_time() - t_upd_start);

    // 500 ms donanım kapısı ile gerçek frekans sayımı
    pcnt_unit_clear_count(pcnt_unit);
    int64_t t0 = esp_timer_get_time();
    vTaskDelay(pdMS_TO_TICKS(500));
    int count = 0;
    pcnt_unit_get_count(pcnt_unit, &count);
    int64_t dt_us = esp_timer_get_time() - t0;

    double f_meas = (double)count * (1000000.0 / (double)dt_us);

    xSemaphoreTake(stateMutex, portMAX_DELAY);
    state.f_meas_hz = f_meas;
    state.core1_latency_us = upd_us;
    xSemaphoreGive(stateMutex);
  }
}

// Core 0: BME280 okuma, termodinamik hesap ve CSV telemetri
void core0TelemetryTask(void *pv) {
  Serial.println("time_s,T_C,P_Pa,RH_pct,c_ms,mode_n,f_cmd_Hz,f_meas_Hz,err_Hz,upd_us");
  int64_t t_boot = esp_timer_get_time();

  for (;;) {
    double T  = bme.readTemperature();
    double P  = bme.readPressure();
    double RH = bme.readHumidity();

    double c  = computeSpeedOfSound(T, P, RH);
    int n     = (int)llround((2.0 * L_CHAMBER_M * F0_TARGET) / c);
    double fc = (n * c) / (2.0 * L_CHAMBER_M);

    double fm;
    uint32_t lat;
    xSemaphoreTake(stateMutex, portMAX_DELAY);
    state.T_c = T; state.P_pa = P; state.RH_pct = RH;
    state.c_ms = c; state.mode_n = n; state.f_cmd_hz = fc;
    fm = state.f_meas_hz;
    lat = state.core1_latency_us;
    xSemaphoreGive(stateMutex);

    double t_s = (esp_timer_get_time() - t_boot) / 1e6;
    if (fm > 1000.0) {
      Serial.printf("%.2f,%.2f,%.1f,%.2f,%.3f,%d,%.2f,%.2f,%.2f,%lu\n",
                    t_s, T, P, RH, c, n, fc, fm, (fm - fc), (unsigned long)lat);
    }
    vTaskDelay(pdMS_TO_TICKS(1000));
  }
}

void setup() {
  Serial.begin(115200);
  delay(1500);
  Wire.begin(I2C_SDA_PIN, I2C_SCL_PIN);

  if (!bme.begin(0x76) && !bme.begin(0x77)) {
    Serial.println("ERROR: BME280 bulunamadi (0x76/0x77)!");
    while (1) delay(1000);
  }

  stateMutex = xSemaphoreCreateMutex();
  setupMCPWM();
  setupPCNT();

  xTaskCreatePinnedToCore(core1ControlTask,   "Core1_MCPWM", 4096, nullptr, 5, nullptr, 1);
  xTaskCreatePinnedToCore(core0TelemetryTask, "Core0_BME",   4096, nullptr, 3, nullptr, 0);
}

void loop() {
  vTaskDelay(pdMS_TO_TICKS(1000));
}