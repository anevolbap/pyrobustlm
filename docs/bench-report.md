# Benchmark report

Element-wise comparison between `pylmrob` and `robustbase::lmrob` on a fixed corpus of fits. Re-generate with::

    Rscript scripts/benchmark.R
    python  scripts/benchmark.py
    python  scripts/build_bench_report.py

## Headline (across 34 cases)

- Coefficient max-relative-error: median 3.07e-11, max 1.98e-03
- Scale relative error: median 4.16e-09, max 3.45e-03
- Cov diagonal max-rerr: median 2.02e-07, max 5.20e-01
- Runtime ratio (py/R): median 4.40x, min 1.70x, max 8.97x
- Runtime ratio (py engine_c/R): median 1.52x, min 0.77x, max 5.07x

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
| classical_aircraft | bisquare | 23x5 | 3.8 | 24.9 | 6.49x | 4.9 | 1.26x |
| classical_coleman | bisquare | 20x6 | 4.1 | 25.0 | 6.09x | 4.8 | 1.16x |
| classical_delivery | bisquare | 25x3 | 3.1 | 24.0 | 7.74x | 4.7 | 1.52x |
| classical_hbk | bisquare | 75x4 | 5.3 | 28.0 | 5.25x | 8.7 | 1.64x |
| classical_pension | bisquare | 18x2 | 2.3 | 20.9 | 8.97x | 3.8 | 1.64x |
| classical_phosphor | bisquare | 18x3 | 2.8 | 22.6 | 8.04x | 3.8 | 1.35x |
| classical_salinity | bisquare | 28x4 | 3.7 | 24.6 | 6.61x | 5.1 | 1.37x |
| classical_stackloss | bisquare | 21x4 | 3.3 | 24.4 | 7.47x | 4.2 | 1.28x |
| classical_starsCYG | bisquare | 47x2 | 3.5 | 23.1 | 6.61x | 5.2 | 1.50x |
| classical_wood | bisquare | 20x6 | 4.2 | 24.9 | 5.99x | 4.6 | 1.11x |
| psi_bisquare | bisquare | 21x4 | 3.3 | 24.4 | 7.48x | 4.1 | 1.25x |
| psi_ggw | ggw | 21x4 | 5.8 | 27.4 | 4.72x | 6.6 | 1.13x |
| psi_hampel | hampel | 21x4 | 3.5 | 25.6 | 7.36x | 5.0 | 1.43x |
| psi_lqq | lqq | 21x4 | 4.0 | 26.0 | 6.53x | 5.5 | 1.38x |
| psi_optimal | optimal | 21x4 | 3.4 | 23.6 | 6.98x | 4.1 | 1.22x |
| setting_KS2011_stackloss | lqq | 21x4 | 5.1 | 27.5 | 5.35x | 6.7 | 1.31x |
| setting_KS2014_stackloss | lqq | 21x4 | 8.7 | 27.8 | 3.19x | 6.7 | 0.77x |
| synth_bisquare_n2000_p20 | bisquare | 2000x21 | 329.6 | 715.8 | 2.17x | 531.1 | 1.61x |
| synth_bisquare_n500_p10 | bisquare | 500x11 | 41.7 | 92.7 | 2.22x | 66.9 | 1.61x |
| synth_ggw_n2000_p20 | ggw | 2000x21 | 620.9 | 1054.8 | 1.70x | 863.8 | 1.39x |
| synth_ggw_n500_p10 | ggw | 500x11 | 75.0 | 161.2 | 2.15x | 132.7 | 1.77x |
| synth_hampel_n2000_p20 | hampel | 2000x21 | 372.0 | 751.1 | 2.02x | 721.0 | 1.94x |
| synth_hampel_n500_p10 | hampel | 500x11 | 48.6 | 129.9 | 2.67x | 102.8 | 2.12x |
| synth_lqq_n2000_p20 | lqq | 2000x21 | 463.1 | 943.8 | 2.04x | 744.4 | 1.61x |
| synth_lqq_n500_p10 | lqq | 500x11 | 53.8 | 135.6 | 2.52x | 108.4 | 2.01x |
| synth_n10000_p20 | bisquare | 10000x21 | 529.2 | 2935.2 | 5.55x | 2684.1 | 5.07x |
| synth_n10000_p50 | bisquare | 10000x51 | 1957.7 | 7412.2 | 3.79x | 7293.2 | 3.73x |
| synth_n1000_p10 | bisquare | 1000x11 | 111.4 | 273.2 | 2.45x | 180.5 | 1.62x |
| synth_n100_p5 | bisquare | 100x6 | 8.2 | 33.6 | 4.07x | 12.7 | 1.54x |
| synth_n2000_p20 | bisquare | 2000x21 | 382.8 | 692.3 | 1.81x | 531.3 | 1.39x |
| synth_n5000_p20 | bisquare | 5000x21 | 416.0 | 1584.0 | 3.81x | 1326.9 | 3.19x |
| synth_n500_p10 | bisquare | 500x11 | 41.7 | 92.7 | 2.22x | 66.8 | 1.60x |
| synth_optimal_n2000_p20 | optimal | 2000x21 | 373.4 | 771.4 | 2.07x | 565.0 | 1.51x |
| synth_optimal_n500_p10 | optimal | 500x11 | 47.4 | 101.7 | 2.15x | 75.6 | 1.60x |

## Coverage

- Cases in both: 34
- Only R: (none)
- Only py: (none)
