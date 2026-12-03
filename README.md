# Sonic-Sift: Analytical Feasibility, 2D Axisymmetric Acoustic Modeling, and Embedded Controller Bench Verification of an Ultrasonic Aerosol Pre-Separator

**Published:** December 2, 2026 | **Version:** v3.3 | **Technical note** · `Open`

## Authors/Creators

- Sayın, Alp Arslan (Project leader)¹

## Description

This repository archives the open-source numerical solver, tabular PDE audit summary, 300 DPI spatial acoustic field maps, embedded ESP32-S3 firmware, and benchtop controller tracking dataset accompanying the manuscript *"Sonic-Sift: Analytical Feasibility, 2D Axisymmetric Acoustic Modeling, and Embedded Controller Bench Verification of an Ultrasonic Aerosol Pre-Separator"* (Author: Alp Arslan Sayın, Atatürk University / Noxa Corp., ORCID: [0009-0007-4610-0727](https://orcid.org/0009-0007-4610-0727)).

### Scope & Key Contents

Sonic-Sift is modeled as a non-consumable 40 kHz ultrasonic agglomeration and inertial slit-impaction pre-conditioning stage for warm, high-concentration industrial particulate streams (C_m ~ 1–5 g/m³, <= 45 °C), positioned upstream of conventional cyclones, pulse-jet baghouses, electrostatic precipitators, or polishing HEPA media rather than as a standalone ambient indoor air purifier.

- **2D Axisymmetric Helmholtz PDE Modeling (`sonic_sift_helmholtz_v3.py`, `helmholtz_v3_summary.csv`, & 300 DPI Maps `sonic_sift_helmholtz_2d_v3.png` / `sonic_sift_spl_contour_v3.png`):** Sparse finite-difference cylindrical Helmholtz solver (D = 100 mm, L = 180 mm) evaluated across four mesh resolutions (h = 1.00, 0.50, 0.35, and 0.25 mm; up to 144,921 nodes / 34.55 PPW), tracking multimode cavity resonance from 39.575 kHz (h = 0.50 mm, 142.08 dB) through 39.655 kHz (h = 0.35 mm, 140.83 dB, SPL_max = 159.77 dB, P_ac = 0.239 W) to 39.735 kHz (h = 0.25 mm, 141.73 dB, P_ac = 0.291 W, Delta f_disp = -54.8 Hz; continuum estimate 39.8–39.9 kHz +/- 50 Hz) under hypothetical v_0 = 0.45 m/s drive. Direct 2D PDE sensitivity audits show that increasing wall/reflector impedance to bulk polycarbonate (zeta = 6,000) shifts SPL_avg by only +1.61 dB (confirming open-port radiation dominance within the 2D surrogate's 47x oversized exhaust band), whereas 5.0 g/m³ particulate viscous damping (alpha_part = 0.41 Np/m; alpha_tot = 0.56 Np/m) reduces SPL_avg by 2.46–2.93 dB and lowers U_g,rms by 24.5% (0.53 -> 0.40 m/s).

- **Embedded Controller Loopback Bench Verification (`bench_frequency_tracking_log.csv` & `ESP32-S3_firmware.ino`):** Dual-core ESP32-S3 firmware (Core 0: BME280 telemetry and UI; Core 1: 40 MHz MCPWM frequency synthesis and 500 ms PCNT hardware loopback counter) and the N = 118 thermal-pulse bench dataset (18.64–49.06 °C, 10.21–68.32% RH, c = 342.930–360.584 m/s), confirming automated integer mode-hopping (n = 42 -> 41 -> 40) within 39.51–40.49 kHz (+/-20 Hz MCPWM quantization step) at 14–29 us observed Core 1 update latency (1–3 us idle). Open-air 12.20 V TC4427 bench current measurements across two 16 mm piezos (0.00–0.01 A on a 10 A multimeter range; <= 0.61 W nominal / <= 0.92 W quantization ceiling extrapolated to 10 elements, dominated by capacitive switching draw) establish the electro-acoustic scaling required before dust-tunnel testing.

- **Analytical Aerosol & Hydraulic Feasibility Audit:** Two-decade parametric sweep of assumed coagulation kernels across K_eff in [10^-12, 10^-10] m³/s for fractal aggregates (D_f = 2.2, mean residence time 1.85 s, Q = 0.764 L/s, U_slot = 7.64 m/s), spanning 3.8% (orthokinetic baseline) to 90.3% (upper-bound wake assumption) modeled PM2.5 surrogate slit capture in 5.0 g/m³ streams (vs. +1.45% aggregate-number / +0.39% aerodynamic diameter growth in 500 ug/m³ severe urban haze) and bracketed clean-vane hydraulic pressure drops (12.5 Pa idealized turning plus 0.17 Pa upstream chamber loss; 65.2–98.5 Pa including sharp slit contraction and unrecovered exit kinetic losses).

> **Note on Experimental Scope:** This release covers 2D numerical PDE modeling, analytical aerosol/hydraulic feasibility auditing, and electronic/controller benchtop verification. Calibrated 1/4" ultrasonic microphone cavity mapping, full 3D non-axisymmetric FEM/CFD-DEM simulations, and controlled dust-tunnel OPC/cascade-impactor trials are not included in this release and remain planned for subsequent experimental phases.
