# Benchmark report

Element-wise comparison between `pylmrob` and `robustbase::lmrob` on a fixed corpus of fits. Re-generate with::

    Rscript scripts/benchmark.R
    python  scripts/benchmark.py
    python  scripts/build_bench_report.py

## Headline (across 34 cases)

- Coefficient max-relative-error: median 3.07e-11, max 1.98e-03
- Scale relative error: median 4.16e-09, max 3.45e-03
- Cov diagonal max-rerr: median 2.02e-07, max 5.20e-01
- Runtime ratio (py/R): median 3.54x, min 1.64x, max 5.81x
- Runtime ratio (py engine_c/R): median 1.62x, min 0.85x, max 4.99x

## Environment

- pylmrob: 0.5.33
- Python: 3.12.16
- Platform: Linux-7.0.0-1024-azure-x86_64-with-glibc2.43
- robustbase: 0.99.7
- R: R version 4.6.2 (2026-10-29)

## Numerical accuracy: max relative error vs R

| case | psi | n_x_p | max coef rerr | scale rerr | cov diag max rerr |
|---|---|---|---|---|---|
| classical_aircraft | bisquare | 23x5 | 1.04e-07 | 1.15e-07 | 2.78e-07 |
| classical_coleman | bisquare | 20x6 | 9.88e-08 | 4.57e-07 | 2.98e-07 |
| classical_delivery | bisquare | 25x3 | 5.02e-07 | 1.20e-05 | 2.12e-05 |
| classical_hbk | bisquare | 75x4 | 5.03e-11 | 2.51e-09 | 1.29e-08 |
| classical_pension | bisquare | 18x2 | 1.50e-06 | 2.53e-06 | 1.00e-05 |
| classical_phosphor | bisquare | 18x3 | 6.27e-08 | 4.29e-07 | 3.86e-07 |
| classical_salinity | bisquare | 28x4 | 4.50e-08 | 8.36e-07 | 6.46e-07 |
| classical_stackloss | bisquare | 21x4 | 5.68e-07 | 1.43e-06 | 4.16e-06 |
| classical_starsCYG | bisquare | 47x2 | 1.69e-12 | 4.21e-12 | 3.84e-07 |
| classical_wood | bisquare | 20x6 | 1.91e-09 | 2.12e-07 | 6.92e-08 |
| psi_bisquare | bisquare | 21x4 | 5.68e-07 | 1.43e-06 | 4.16e-06 |
| psi_ggw | ggw | 21x4 | 1.33e-03 | 2.51e-03 | 5.20e-01 |
| psi_hampel | hampel | 21x4 | 1.98e-03 | 3.45e-03 | 4.01e-01 |
| psi_lqq | lqq | 21x4 | 1.86e-06 | 3.69e-06 | 7.91e-06 |
| psi_optimal | optimal | 21x4 | 5.66e-16 | 5.80e-07 | 8.87e-14 |
| setting_KS2011_stackloss | lqq | 21x4 | 7.42e-08 | 8.73e-08 | 3.04e-07 |
| setting_KS2014_stackloss | lqq | 21x4 | 7.31e-08 | 8.61e-08 | 3.00e-07 |
| synth_bisquare_n2000_p20 | bisquare | 2000x21 | 3.48e-13 | 1.78e-11 | 3.74e-08 |
| synth_bisquare_n500_p10 | bisquare | 500x11 | 1.04e-12 | 3.36e-11 | 7.76e-08 |
| synth_ggw_n2000_p20 | ggw | 2000x21 | 1.95e-12 | 8.82e-11 | 2.43e-07 |
| synth_ggw_n500_p10 | ggw | 500x11 | 1.49e-13 | 8.35e-12 | 1.46e-08 |
| synth_hampel_n2000_p20 | hampel | 2000x21 | 2.75e-12 | 7.83e-11 | 1.62e-07 |
| synth_hampel_n500_p10 | hampel | 500x11 | 1.66e-12 | 2.71e-11 | 4.13e-07 |
| synth_lqq_n2000_p20 | lqq | 2000x21 | 7.47e-12 | 3.30e-10 | 3.43e-07 |
| synth_lqq_n500_p10 | lqq | 500x11 | 2.64e-13 | 3.65e-12 | 1.01e-08 |
| synth_n10000_p20 | bisquare | 10000x21 | 5.85e-11 | 5.81e-09 | 1.98e-08 |
| synth_n10000_p50 | bisquare | 10000x51 | 1.11e-11 | 1.39e-09 | 2.22e-08 |
| synth_n1000_p10 | bisquare | 1000x11 | 3.94e-14 | 3.92e-12 | 3.39e-09 |
| synth_n100_p5 | bisquare | 100x6 | 2.14e-12 | 5.35e-11 | 9.68e-09 |
| synth_n2000_p20 | bisquare | 2000x21 | 3.48e-13 | 1.78e-11 | 3.74e-08 |
| synth_n5000_p20 | bisquare | 5000x21 | 1.13e-10 | 8.35e-09 | 9.11e-09 |
| synth_n500_p10 | bisquare | 500x11 | 1.04e-12 | 3.36e-11 | 7.76e-08 |
| synth_optimal_n2000_p20 | optimal | 2000x21 | 1.35e-13 | 1.53e-12 | 1.11e-07 |
| synth_optimal_n500_p10 | optimal | 500x11 | 1.45e-13 | 3.95e-12 | 1.52e-07 |

## Runtime: median over 11 reps (lower is better)

| case | psi | n_x_p | R (ms) | py (ms) | py/R | py engine_c (ms) | py engine_c/R |
|---|---|---|---|---|---|---|---|
| classical_aircraft | bisquare | 23x5 | 2.4 | 9.7 | 4.09x | 3.2 | 1.37x |
| classical_coleman | bisquare | 20x6 | 2.5 | 9.8 | 3.95x | 3.3 | 1.32x |
| classical_delivery | bisquare | 25x3 | 1.9 | 9.3 | 4.94x | 3.3 | 1.74x |
| classical_hbk | bisquare | 75x4 | 3.4 | 12.2 | 3.58x | 6.2 | 1.82x |
| classical_pension | bisquare | 18x2 | 1.4 | 8.1 | 5.81x | 2.7 | 1.92x |
| classical_phosphor | bisquare | 18x3 | 1.6 | 8.5 | 5.21x | 2.6 | 1.60x |
| classical_salinity | bisquare | 28x4 | 2.8 | 9.7 | 3.50x | 3.6 | 1.31x |
| classical_stackloss | bisquare | 21x4 | 2.0 | 9.4 | 4.65x | 2.9 | 1.43x |
| classical_starsCYG | bisquare | 47x2 | 2.1 | 9.4 | 4.43x | 3.7 | 1.73x |
| classical_wood | bisquare | 20x6 | 2.6 | 9.9 | 3.75x | 3.1 | 1.18x |
| psi_bisquare | bisquare | 21x4 | 2.0 | 9.4 | 4.71x | 2.8 | 1.40x |
| psi_ggw | ggw | 21x4 | 3.5 | 11.5 | 3.24x | 4.8 | 1.34x |
| psi_hampel | hampel | 21x4 | 2.2 | 10.3 | 4.67x | 3.6 | 1.63x |
| psi_lqq | lqq | 21x4 | 2.4 | 10.7 | 4.39x | 4.1 | 1.66x |
| psi_optimal | optimal | 21x4 | 2.2 | 9.1 | 4.18x | 3.0 | 1.36x |
| setting_KS2011_stackloss | lqq | 21x4 | 3.2 | 11.3 | 3.59x | 4.7 | 1.49x |
| setting_KS2014_stackloss | lqq | 21x4 | 5.6 | 11.0 | 1.96x | 4.8 | 0.85x |
| synth_bisquare_n2000_p20 | bisquare | 2000x21 | 234.3 | 460.9 | 1.97x | 314.5 | 1.34x |
| synth_bisquare_n500_p10 | bisquare | 500x11 | 27.2 | 53.6 | 1.97x | 44.5 | 1.63x |
| synth_ggw_n2000_p20 | ggw | 2000x21 | 346.2 | 566.9 | 1.64x | 535.0 | 1.55x |
| synth_ggw_n500_p10 | ggw | 500x11 | 48.7 | 102.0 | 2.09x | 92.7 | 1.90x |
| synth_hampel_n2000_p20 | hampel | 2000x21 | 257.8 | 487.0 | 1.89x | 483.1 | 1.87x |
| synth_hampel_n500_p10 | hampel | 500x11 | 32.6 | 80.4 | 2.46x | 73.7 | 2.26x |
| synth_lqq_n2000_p20 | lqq | 2000x21 | 277.6 | 486.0 | 1.75x | 491.0 | 1.77x |
| synth_lqq_n500_p10 | lqq | 500x11 | 35.7 | 83.8 | 2.35x | 75.3 | 2.11x |
| synth_n10000_p20 | bisquare | 10000x21 | 331.5 | 1753.4 | 5.29x | 1654.3 | 4.99x |
| synth_n10000_p50 | bisquare | 10000x51 | 1156.5 | 4402.0 | 3.81x | 4233.6 | 3.66x |
| synth_n1000_p10 | bisquare | 1000x11 | 69.7 | 203.5 | 2.92x | 105.8 | 1.52x |
| synth_n100_p5 | bisquare | 100x6 | 5.9 | 15.6 | 2.63x | 9.0 | 1.52x |
| synth_n2000_p20 | bisquare | 2000x21 | 237.1 | 465.1 | 1.96x | 320.0 | 1.35x |
| synth_n5000_p20 | bisquare | 5000x21 | 261.4 | 999.2 | 3.82x | 788.9 | 3.02x |
| synth_n500_p10 | bisquare | 500x11 | 27.7 | 52.9 | 1.91x | 44.7 | 1.61x |
| synth_optimal_n2000_p20 | optimal | 2000x21 | 259.5 | 498.3 | 1.92x | 510.3 | 1.97x |
| synth_optimal_n500_p10 | optimal | 500x11 | 30.4 | 61.4 | 2.02x | 52.5 | 1.73x |

## Coverage

- Cases in both: 34
- Only R: (none)
- Only py: (none)
