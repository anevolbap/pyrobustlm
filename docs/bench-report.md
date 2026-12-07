# Benchmark report

Element-wise comparison between `pylmrob` and `robustbase::lmrob` on a fixed corpus of fits. Re-generate with::

    Rscript scripts/benchmark.R
    python  scripts/benchmark.py
    python  scripts/build_bench_report.py

## Headline (across 34 cases)

- Coefficient max-relative-error: median 3.07e-11, max 1.98e-03
- Scale relative error: median 4.16e-09, max 3.45e-03
- Cov diagonal max-rerr: median 2.02e-07, max 5.20e-01
- Runtime ratio (py/R): median 4.31x, min 1.52x, max 9.07x
- Runtime ratio (py engine_c/R): median 1.42x, min 0.74x, max 5.06x

## Environment

- pylmrob: 0.5.33
- Python: 3.12.16
- Platform: Linux-7.0.0-1020-azure-x86_64-with-glibc2.43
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
| psi_optimal | optimal | 21x4 | 1.44e-15 | 5.80e-07 | 1.72e-13 |
| setting_KS2011_stackloss | lqq | 21x4 | 7.42e-08 | 8.73e-08 | 3.04e-07 |
| setting_KS2014_stackloss | lqq | 21x4 | 7.31e-08 | 8.61e-08 | 3.00e-07 |
| synth_bisquare_n2000_p20 | bisquare | 2000x21 | 3.51e-13 | 1.78e-11 | 3.74e-08 |
| synth_bisquare_n500_p10 | bisquare | 500x11 | 1.04e-12 | 3.36e-11 | 7.76e-08 |
| synth_ggw_n2000_p20 | ggw | 2000x21 | 1.95e-12 | 8.82e-11 | 2.43e-07 |
| synth_ggw_n500_p10 | ggw | 500x11 | 1.50e-13 | 8.35e-12 | 1.46e-08 |
| synth_hampel_n2000_p20 | hampel | 2000x21 | 2.75e-12 | 7.83e-11 | 1.62e-07 |
| synth_hampel_n500_p10 | hampel | 500x11 | 1.66e-12 | 2.71e-11 | 4.13e-07 |
| synth_lqq_n2000_p20 | lqq | 2000x21 | 7.47e-12 | 3.30e-10 | 3.43e-07 |
| synth_lqq_n500_p10 | lqq | 500x11 | 2.67e-13 | 3.65e-12 | 1.01e-08 |
| synth_n10000_p20 | bisquare | 10000x21 | 5.85e-11 | 5.81e-09 | 1.98e-08 |
| synth_n10000_p50 | bisquare | 10000x51 | 1.12e-11 | 1.39e-09 | 2.22e-08 |
| synth_n1000_p10 | bisquare | 1000x11 | 3.86e-14 | 3.92e-12 | 3.39e-09 |
| synth_n100_p5 | bisquare | 100x6 | 2.14e-12 | 5.35e-11 | 9.68e-09 |
| synth_n2000_p20 | bisquare | 2000x21 | 3.51e-13 | 1.78e-11 | 3.74e-08 |
| synth_n5000_p20 | bisquare | 5000x21 | 1.13e-10 | 8.35e-09 | 9.11e-09 |
| synth_n500_p10 | bisquare | 500x11 | 1.04e-12 | 3.36e-11 | 7.76e-08 |
| synth_optimal_n2000_p20 | optimal | 2000x21 | 1.38e-13 | 1.53e-12 | 1.11e-07 |
| synth_optimal_n500_p10 | optimal | 500x11 | 1.44e-13 | 3.95e-12 | 1.52e-07 |

## Runtime: median over 11 reps (lower is better)

| case | psi | n_x_p | R (ms) | py (ms) | py/R | py engine_c (ms) | py engine_c/R |
|---|---|---|---|---|---|---|---|
| classical_aircraft | bisquare | 23x5 | 4.0 | 25.9 | 6.51x | 4.9 | 1.23x |
| classical_coleman | bisquare | 20x6 | 4.2 | 26.4 | 6.33x | 4.8 | 1.14x |
| classical_delivery | bisquare | 25x3 | 3.2 | 24.8 | 7.86x | 4.8 | 1.50x |
| classical_hbk | bisquare | 75x4 | 5.4 | 29.1 | 5.37x | 8.8 | 1.62x |
| classical_pension | bisquare | 18x2 | 2.4 | 21.7 | 9.07x | 3.9 | 1.62x |
| classical_phosphor | bisquare | 18x3 | 2.8 | 23.7 | 8.32x | 3.8 | 1.34x |
| classical_salinity | bisquare | 28x4 | 3.7 | 25.7 | 6.97x | 5.1 | 1.39x |
| classical_stackloss | bisquare | 21x4 | 3.3 | 25.5 | 7.69x | 4.1 | 1.24x |
| classical_starsCYG | bisquare | 47x2 | 3.5 | 24.3 | 6.87x | 5.3 | 1.50x |
| classical_wood | bisquare | 20x6 | 4.4 | 26.0 | 5.96x | 4.7 | 1.07x |
| psi_bisquare | bisquare | 21x4 | 3.3 | 27.1 | 8.11x | 4.1 | 1.23x |
| psi_ggw | ggw | 21x4 | 6.0 | 28.7 | 4.76x | 6.7 | 1.11x |
| psi_hampel | hampel | 21x4 | 3.6 | 28.1 | 7.89x | 5.0 | 1.42x |
| psi_lqq | lqq | 21x4 | 4.1 | 27.3 | 6.67x | 5.6 | 1.36x |
| psi_optimal | optimal | 21x4 | 3.7 | 25.9 | 7.09x | 4.2 | 1.14x |
| setting_KS2011_stackloss | lqq | 21x4 | 5.5 | 28.8 | 5.28x | 6.9 | 1.26x |
| setting_KS2014_stackloss | lqq | 21x4 | 9.3 | 28.9 | 3.09x | 6.9 | 0.74x |
| synth_bisquare_n2000_p20 | bisquare | 2000x21 | 385.4 | 632.9 | 1.64x | 441.4 | 1.15x |
| synth_bisquare_n500_p10 | bisquare | 500x11 | 41.7 | 94.0 | 2.26x | 67.2 | 1.61x |
| synth_ggw_n2000_p20 | ggw | 2000x21 | 608.2 | 1005.9 | 1.65x | 860.6 | 1.42x |
| synth_ggw_n500_p10 | ggw | 500x11 | 74.7 | 163.5 | 2.19x | 133.1 | 1.78x |
| synth_hampel_n2000_p20 | hampel | 2000x21 | 433.5 | 867.3 | 2.00x | 714.5 | 1.65x |
| synth_hampel_n500_p10 | hampel | 500x11 | 49.1 | 131.8 | 2.68x | 102.9 | 2.10x |
| synth_lqq_n2000_p20 | lqq | 2000x21 | 469.1 | 840.9 | 1.79x | 739.6 | 1.58x |
| synth_lqq_n500_p10 | lqq | 500x11 | 54.2 | 137.1 | 2.53x | 108.8 | 2.01x |
| synth_n10000_p20 | bisquare | 10000x21 | 525.9 | 3033.0 | 5.77x | 2663.7 | 5.06x |
| synth_n10000_p50 | bisquare | 10000x51 | 1959.5 | 7440.0 | 3.80x | 7100.1 | 3.62x |
| synth_n1000_p10 | bisquare | 1000x11 | 111.7 | 268.9 | 2.41x | 180.1 | 1.61x |
| synth_n100_p5 | bisquare | 100x6 | 9.1 | 34.7 | 3.81x | 12.8 | 1.41x |
| synth_n2000_p20 | bisquare | 2000x21 | 392.2 | 634.0 | 1.62x | 523.0 | 1.33x |
| synth_n5000_p20 | bisquare | 5000x21 | 415.2 | 1605.4 | 3.87x | 1357.7 | 3.27x |
| synth_n500_p10 | bisquare | 500x11 | 42.0 | 94.1 | 2.24x | 67.2 | 1.60x |
| synth_optimal_n2000_p20 | optimal | 2000x21 | 438.5 | 667.1 | 1.52x | 559.8 | 1.28x |
| synth_optimal_n500_p10 | optimal | 500x11 | 47.7 | 103.4 | 2.17x | 75.8 | 1.59x |

## Coverage

- Cases in both: 34
- Only R: (none)
- Only py: (none)
