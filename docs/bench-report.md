# Benchmark report

Element-wise comparison between `pylmrob` and `robustbase::lmrob` on a fixed corpus of fits. Re-generate with::

    Rscript scripts/benchmark.R
    python  scripts/benchmark.py
    python  scripts/build_bench_report.py

## Headline (across 34 cases)

- Coefficient max-relative-error: median 3.07e-11, max 1.98e-03
- Scale relative error: median 4.16e-09, max 3.45e-03
- Cov diagonal max-rerr: median 2.02e-07, max 5.20e-01
- Runtime ratio (py/R): median 3.78x, min 1.46x, max 6.88x
- Runtime ratio (py engine_c/R): median 1.51x, min 0.79x, max 4.95x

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
| classical_aircraft | bisquare | 23x5 | 3.8 | 18.3 | 4.82x | 5.0 | 1.32x |
| classical_coleman | bisquare | 20x6 | 4.1 | 18.7 | 4.53x | 4.9 | 1.19x |
| classical_delivery | bisquare | 25x3 | 3.1 | 17.3 | 5.67x | 4.9 | 1.60x |
| classical_hbk | bisquare | 75x4 | 5.5 | 21.9 | 4.02x | 9.1 | 1.66x |
| classical_pension | bisquare | 18x2 | 2.2 | 15.4 | 6.88x | 4.0 | 1.79x |
| classical_phosphor | bisquare | 18x3 | 2.8 | 16.1 | 5.84x | 3.9 | 1.42x |
| classical_salinity | bisquare | 28x4 | 3.6 | 18.2 | 5.00x | 5.3 | 1.46x |
| classical_stackloss | bisquare | 21x4 | 3.2 | 18.1 | 5.56x | 4.2 | 1.31x |
| classical_starsCYG | bisquare | 47x2 | 3.4 | 17.3 | 5.05x | 5.5 | 1.60x |
| classical_wood | bisquare | 20x6 | 4.2 | 18.4 | 4.41x | 4.8 | 1.16x |
| psi_bisquare | bisquare | 21x4 | 3.2 | 17.6 | 5.45x | 4.2 | 1.30x |
| psi_ggw | ggw | 21x4 | 5.5 | 21.0 | 3.79x | 6.9 | 1.25x |
| psi_hampel | hampel | 21x4 | 3.5 | 19.1 | 5.49x | 5.3 | 1.52x |
| psi_lqq | lqq | 21x4 | 4.0 | 19.4 | 4.90x | 5.8 | 1.47x |
| psi_optimal | optimal | 21x4 | 3.4 | 17.3 | 5.15x | 4.3 | 1.29x |
| setting_KS2011_stackloss | lqq | 21x4 | 5.1 | 20.6 | 4.03x | 6.8 | 1.34x |
| setting_KS2014_stackloss | lqq | 21x4 | 8.7 | 20.7 | 2.38x | 6.9 | 0.79x |
| synth_bisquare_n2000_p20 | bisquare | 2000x21 | 425.1 | 725.4 | 1.71x | 564.4 | 1.33x |
| synth_bisquare_n500_p10 | bisquare | 500x11 | 44.7 | 90.4 | 2.02x | 71.2 | 1.59x |
| synth_ggw_n2000_p20 | ggw | 2000x21 | 643.6 | 1014.0 | 1.58x | 914.9 | 1.42x |
| synth_ggw_n500_p10 | ggw | 500x11 | 76.6 | 164.9 | 2.15x | 142.3 | 1.86x |
| synth_hampel_n2000_p20 | hampel | 2000x21 | 471.0 | 889.0 | 1.89x | 770.1 | 1.63x |
| synth_hampel_n500_p10 | hampel | 500x11 | 53.6 | 135.8 | 2.53x | 115.0 | 2.15x |
| synth_lqq_n2000_p20 | lqq | 2000x21 | 505.7 | 936.0 | 1.85x | 758.8 | 1.50x |
| synth_lqq_n500_p10 | lqq | 500x11 | 58.8 | 137.9 | 2.35x | 116.9 | 1.99x |
| synth_n10000_p20 | bisquare | 10000x21 | 561.5 | 3038.6 | 5.41x | 2778.5 | 4.95x |
| synth_n10000_p50 | bisquare | 10000x51 | 2269.1 | 7930.4 | 3.49x | 7741.1 | 3.41x |
| synth_n1000_p10 | bisquare | 1000x11 | 93.1 | 254.0 | 2.73x | 179.6 | 1.93x |
| synth_n100_p5 | bisquare | 100x6 | 8.7 | 27.4 | 3.14x | 13.5 | 1.55x |
| synth_n2000_p20 | bisquare | 2000x21 | 453.7 | 662.0 | 1.46x | 583.0 | 1.28x |
| synth_n5000_p20 | bisquare | 5000x21 | 450.6 | 1698.9 | 3.77x | 1473.8 | 3.27x |
| synth_n500_p10 | bisquare | 500x11 | 45.2 | 90.1 | 2.00x | 71.1 | 1.57x |
| synth_optimal_n2000_p20 | optimal | 2000x21 | 474.4 | 785.0 | 1.65x | 604.4 | 1.27x |
| synth_optimal_n500_p10 | optimal | 500x11 | 51.5 | 100.4 | 1.95x | 80.4 | 1.56x |

## Coverage

- Cases in both: 34
- Only R: (none)
- Only py: (none)
