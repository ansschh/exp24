# Numerical Simulation Suite

N_SIM = 250

BLOCK_LEN = 15

## Simulation summary

| result                                     |     value |
|:-------------------------------------------|----------:|
| R4 prefactor truth selected M1 fraction    |  1        |
| R4 M0 apparent Eg median                   |  0.665428 |
| R4 M1 true Eg from B                       |  0.457074 |
| R4 M1 recovered C median                   | -4.04573  |
| R4 true C                                  | -4.04208  |
| R1 unequal truth selected unequal fraction |  1        |
| R1 eta recovered median                    |  0.427961 |
| R1 eta true                                |  0.429377 |
| R1 unequal Eg recovered median             |  0.76569  |
| R1 unequal Eg true                         |  0.765609 |

## R4 selection counts

| selected   |   count |
|:-----------|--------:|
| M1         |     250 |

## R1 selection counts

| selected   |   count |
|:-----------|--------:|
| unequal    |     250 |

## Thermal lag signature

|   tau_true_s |   std_if_lag_ignored |   acf1_if_lag_ignored |   max_abs_residual |
|-------------:|---------------------:|----------------------:|-------------------:|
|            0 |          2.98833e-14 |              0.992413 |         2.0961e-12 |
|            5 |          0.000360051 |              0.386154 |         0.00409429 |
|           10 |          0.000720687 |              0.386154 |         0.00819471 |
|           25 |          0.00180612  |              0.386152 |         0.0205328  |
|           50 |          0.003627    |              0.386147 |         0.0412201  |
|          100 |          0.00731364  |              0.386137 |         0.0830635  |
|          200 |          0.0148709   |              0.386107 |         0.168668   |
