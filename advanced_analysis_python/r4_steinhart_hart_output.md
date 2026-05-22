# R4 Steinhart Hart Benchmark

## Model comparison in ln R residual space

| model                 |   n_params |   resid_std_lnR |    rss_lnR |   aic_lnR |   bic_lnR |   acf1_lnR |      Eg_eV |
|:----------------------|-----------:|----------------:|-----------:|----------:|----------:|-----------:|-----------:|
| SH inverted benchmark |          3 |      0.0042747  | 0.00524437 |  -3160.94 |  -3149.93 |   0.806168 | nan        |
| M1 prefactor          |          3 |      0.00682093 | 0.0133527  |  -2889.92 |  -2878.91 |   0.926637 |   0.457074 |
| M0 Arrhenius          |          2 |      0.0376958  | 0.40924    |  -1899.37 |  -1892.03 |   0.997284 |   0.665455 |

## Steinhart Hart coefficients

| coefficient   |       value |
|:--------------|------------:|
| A             | 0.000845316 |
| B             | 0.000224664 |
| C             | 9.85234e-08 |

## Summary

| quantity             |       value |
|:---------------------|------------:|
| SH_A                 | 0.000845316 |
| SH_B                 | 0.000224664 |
| SH_C                 | 9.85234e-08 |
| SH_T_resid_std_K     | 0.0826985   |
| SH_T_resid_max_abs_K | 0.400538    |
| SH_T_resid_acf1      | 0.840717    |
| M0_Eg_eV             | 0.665455    |
| M1_Eg_from_B_eV      | 0.457074    |
| M0_resid_std_lnR     | 0.0376958   |
| M1_resid_std_lnR     | 0.00682093  |
| SH_resid_std_lnR     | 0.0042747   |
| M0_acf1_lnR          | 0.997284    |
| M1_acf1_lnR          | 0.926637    |
| SH_acf1_lnR          | 0.806168    |
