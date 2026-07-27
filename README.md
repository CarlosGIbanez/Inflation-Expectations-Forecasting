# Forecasting Private Inflation Expectations in Mexico

Final project for Econometrics II (FAECO). We forecast the **private-sector expectation of
headline inflation for the close of the next calendar year** in Mexico, using observed annual
inflation and the 28-day TIIE as determinants. Eight time-series specifications are estimated,
compared out-of-sample under a common rolling-window protocol, and used to produce forecasts
for May 2026.

**Team:** Carlos Gorostiza (VAR + DCC-GARCH), Jonathan Guadalupe (ARIMA/ARIMAX),
Raymundo Acosta (DL/ADL/ARDL), José Luis Fernández (SARIMA + structural break).

Sample: **300 monthly observations, May 2001 – April 2026.**

---

## Repository layout

```
Cleaning.ipynb        Python/pandas — builds Data/DATOS.csv from the four raw sources
Pipeline.R            R — the full econometric pipeline (Sections 0–8)
Data/
  TIIE_Banxico.xlsx        28-day TIIE, daily                          — committed
  BanxicoInflacion.csv     Annual headline inflation, monthly          — committed
  DATOS.csv                Analysis dataset produced by Cleaning.ipynb — committed
  Microdatos_1999_01.csv   Survey microdata, 1999–2019 (188 MB)  — NOT committed, see below
  Microdatos_2020_01.csv   Survey microdata, 2020–2026 (172 MB)  — NOT committed, see below
```

The two microdata files are 188 MB and 172 MB, over GitHub's 100 MB per-file limit, so they
are not in this repository. **You only need them to re-run `Cleaning.ipynb`.** To reproduce the
econometrics, `Data/DATOS.csv` is committed and `Pipeline.R` runs against it directly.

## Data sources

All three series come from Banco de México:

| Series | Source |
| --- | --- |
| Annual headline inflation | [SIE, cuadro CP151](https://www.banxico.org.mx/SieInternet/consultarDirectorioInternetAction.do?accion=consultarCuadro&idCuadro=CP151&sector=8&locale=es) |
| Inflation expectations (survey microdata) | [Encuesta de Expectativas](https://www.banxico.org.mx/EncuestaExpectativasWeb/) |
| TIIE, 28 days | [SIE, cuadro CF101](https://www.banxico.org.mx/SieInternet/consultarDirectorioInternetAction.do?accion=consultarCuadro&idCuadro=CF101&sector=18&locale=es) |

## Getting the survey microdata

Skip this section unless you want to re-run `Cleaning.ipynb`. Everything else in the repo works
without it.

The data come from the *Encuesta sobre las Expectativas de los Especialistas en Economía del
Sector Privado*. Banxico publishes it as analyst-level microdata split into two blocks, one
starting January 1999 and one starting January 2020.

1. Open the [Encuesta de Expectativas portal](https://www.banxico.org.mx/EncuestaExpectativasWeb/).
2. Find the microdata download (*microdatos*) and download **both** blocks as CSV — the
   1999-onward file and the 2020-onward file. Banxico serves them under names of the form
   `Microdatos_1999_01` and `Microdatos_2020_01`.
3. Put them in `Data/` with exactly these names, which `Cleaning.ipynb` hard-codes:

```
Data/Microdatos_1999_01.csv
Data/Microdatos_2020_01.csv
```

Check you have the right files before running the notebook. Both are **latin-1** encoded (the
notebook passes `encoding='latin-1'`; UTF-8 will fail on the accented column values) and carry
these columns:

```
NombreAbsolutoCorto, NombreRelativoCorto, NombreAbsolutoLargo,
NombreRelativoLargo, IdAnalista, Dato, FechaEncuesta
```

The notebook keeps only rows where `NombreRelativoCorto == "infgentmas1"`, which is 10,878 rows
across both files for surveys through April 2026 — a useful sanity check that the download is
complete. Banxico adds a survey each month, so a fresher download yields more rows and a longer
sample than the n = 300 reported here.

The other two raw inputs (`TIIE_Banxico.xlsx`, `BanxicoInflacion.csv`) are committed, so you do
not need to re-download them from SIE.

---

## Stage 1 — Data preparation (`Cleaning.ipynb`)

Run this first; it writes `Data/DATOS.csv`, which `Pipeline.R` consumes. Requires the two
microdata files — see [Getting the survey microdata](#getting-the-survey-microdata).

**Expectations.** The two microdata files are concatenated and filtered to
`NombreRelativoCorto == "infgentmas1"` — *"Inflación general al cierre del siguiente año (año t+1)"*.
This is analyst-level data (one row per analyst per survey date), so it is aggregated by
survey date into a consensus: `media`, `mediana`, `std` (dispersion across analysts, i.e.
disagreement) and `n_analistas`.

**Sample cut.** Observations before **May 2001** are dropped. Banxico formally adopted its
inflation-targeting regime (3% ± 1) in June 2001, so the cut isolates the post-adoption regime.

**TIIE.** The daily series is collapsed to monthly by taking the TIIE of the first day of each
month, or the first available day thereafter.

**Inflation.** Date reformatted from `DD/MM/YYYY` to `YYYY-MM-DD`; no other transformation.

The three tables are outer-merged on `Fecha` and written to `Data/DATOS.csv`:

| Column | Description |
| --- | --- |
| `Fecha` | Month, `YYYY-MM-DD` (first of month) |
| `media` | Cross-analyst mean expectation — **the forecast target** |
| `mediana` | Cross-analyst median expectation |
| `std` | Cross-analyst standard deviation (disagreement) |
| `n_analistas` | Number of analysts responding |
| `TIIE` | 28-day TIIE, monthly |
| `Inflacion` | Annual headline inflation, % |

`DATOS.csv` has 301 rows. The last one (2026-05-01) has a TIIE value but no expectation or
inflation yet; `Pipeline.R` drops it, leaving **n = 300**.

## Stage 2 — Econometric pipeline (`Pipeline.R`)

A single self-contained script, organized into eight sections.

### Section 0 — Libraries

Installs (if missing) and loads: `urca`, `tseries`, `forecast`, `ggplot2`, `dplyr`, `tidyr`,
`lubridate`, `vars`, `rmgarch`, `FinTS`, `lmtest`, `dynlm`, `ARDL`, `car`, `sandwich`,
`strucchange`.

### Section 1 — Loading & preprocessing

Loads `Data/DATOS.csv`, drops the incomplete final row, builds `dTIIE` (first difference of
TIIE), and constructs the `ts` objects used throughout (`frequency = 12`, `start = c(2001, 5)`):

- `ts_expected`, `ts_inflation`, `ts_TIIE`, `ts_dTIIE` — univariate
- `var_data` — multivariate matrix for the VAR section
- `ts_Ray` — `(exp, inf, tasa)` matrix for the DL/ADL/ARDL section
- `exo` — three exogenous crisis dummies: `d_2003` (inflation-targeting consolidation),
  `d_2008` (housing crisis), `d_covid` (pandemic and supply-chain disruption)
- `prim_quiebre`, `segu_quiebre` — step dummies at observations 49 and 244, the Bai-Perron
  breakpoints used in Section 6

### Section 2 — Stationarity and unit roots

`evaluar_estacionariedad()` runs ADF (`ur.df`, drift, AIC lag selection) and KPSS (`ur.kpss`)
on each series and prints both conclusions at 5%.

**Result:** expectations I(0), inflation I(0), **TIIE I(1)**, dTIIE I(0). Models therefore use
either TIIE in levels or in first differences depending on the specification.

### Section 3 — VAR models + DCC-GARCH (Carlos)

- **3b.** VAR(Expected, Inflation, dTIIE), p = 12 — the stationary specification.
- **3c.** VAR(Expected, Inflation, TIIE), p = 4 — levels; passes Granger causality for TIIE.
- **3d.** Same variables with the three structural dummies as exogenous regressors, p = 8.
- **3e.** DCC-GARCH(1,1) fitted on the VAR residuals to obtain valid conditional intervals.
- **3f.** Rolling window (window = 200, h = 1), refitting the VAR at every step.

`model_tests()` prints, for each VAR: the summary, a Portmanteau serial-correlation test,
ACF/PACF plots, a multivariate ARCH-LM test, squared-residual plots, and Granger causality.

### Section 4 — ARIMA & ARIMAX (Jonathan)

ADF test plus ACF/PACF in levels and first differences, then a grid search over
`p ∈ 0:3, d ∈ {0,1}, q ∈ 0:2` ranked by AIC — first without exogenous regressors, then with
`xreg = (TIIE, Inflacion)`. Winners: **ARIMA(2,1,2)** and **ARIMAX(3,0,2)**. Residual
diagnostics (`checkresiduals`, Ljung-Box, Jarque-Bera) and a rolling window (200, h = 1) for
both, with a comparative plot.

### Section 5 — DL / ADL / ARDL (Raymundo)

Estimated with `dynlm`; every model reports Breusch-Godfrey (autocorrelation),
Breusch-Pagan (heteroskedasticity) and HAC/Newey-West corrected coefficients.

- **DL(6)** — `exp ~ L(inf, 1:6)`, adaptive expectations
- **ADL(1,6)** — adds the autoregressive term `L(exp, 1)`
- **ARDL(5,1)** — order chosen by `auto_ardl` under AIC
- **ARDL(1,1,0)** — adds contemporaneous `tasa` (TIIE is known in advance, so it may enter
  at time *t*); Pesaran bounds F-test confirms a long-run relationship, which is what licenses
  mixing the I(1) TIIE with the I(0) series

Two rolling-window exercises: K = 12 (section-level diagnostics, with bias t-tests and a
comparative plot) and window = 200 / h = 1 (feeding the global comparison in Section 7).

### Section 6 — SARIMA & structural break (José Luis)

The series is already stationary, but the partial correlogram shows a significant spike at
lag 12, so seasonal differencing is applied. Seven SARIMA candidates are ranked by AIC;
**SARIMA(2,1,2)[2,1,2](12)** wins. Rolling window (200, h = 1) follows.

The structural-break model applies the **Bai-Perron** algorithm (BIC-selected) to
`ts_expected ~ diff(ts_expected)`, encodes the two breakpoints as step dummies, and estimates
via `tslm`. Because `forecast()` cannot project the dummies forward, the one-step forecast and
its 95% interval are computed manually:

```
E(y_{t+1} | I_t) = (β0 − β1·y_t + βq1 + βq2) / (1 − β1)
```

### Section 7 — Model comparison

All eight models are scored on the **same 100-step rolling window** (observations 201–300,
window = 200, h = 1) with RMSE, MAE and MAPE, sorted by RMSE. The top 5 pass to Section 8.

### Section 8 — Forecasts

12-month-ahead forecasts with 80% and 95% bands for the univariate models (ARIMA, ARIMAX,
SARIMA), a 3-month-ahead forecast plus fanchart for the VAR, and one-step point forecasts for
the DL/ADL/ARDL family — but only for models that actually made the top 5, gated at runtime.

---

## Results

### Out-of-sample comparison (rolling window, h = 1)

| Rank | Model | RMSE | MAE | MAPE |
| --- | --- | --- | --- | --- |
| 1 | SARIMA(2,1,2)[2,1,2](12) | 0.1147 | 0.0722 | 1.8578% |
| 2 | ARDL(5,1) | 0.1358 | 0.0767 | 1.9621% |
| 3 | ARDL(1,1,0) | 0.1363 | 0.0715 | 1.8390% |
| 4 | ADL(1,6) | 0.1378 | 0.0772 | 1.9737% |
| 5 | ARIMA(2,1,2) | 0.1437 | 0.0810 | 2.0639% |
| 6 | ARIMAX(3,0,2) | 0.1464 | 0.0866 | 2.2064% |
| 7 | VAR + dummies | 0.1497 | 0.986 | 2.4759% |
| — | ARIMAX with extra regressors (ChatGPT-proposed baseline) | 0.1674 | 1.008 | 2.6779% |

### May 2026 forecasts

| Model | Point | 80% interval | 95% interval |
| --- | --- | --- | --- |
| ARIMA(2,1,2) | 3.8591 | [3.6635, 4.0547] | [3.5599, 4.1583] |
| ARIMAX(3,0,2) | 3.7807 | [3.5840, 3.9773] | [3.4800, 4.0814] |
| SARIMA(2,1,2)[2,1,2](12) | 3.8306 | [3.6674, 3.9939] | [3.5809, 4.0803] |
| Structural break (Bai-Perron) | — | — | [3.4326, 4.6986] |
| VAR + dummies (GARCH interval) | 3.78 | — | [3.507, 4.056] at 70.15% |

### What we found

- **Seasonality matters more than exogenous information.** The SARIMA wins on RMSE, while
  adding TIIE and observed inflation as exogenous regressors (ARIMAX) *worsened* every metric
  relative to plain ARIMA. The extra variables added noise rather than predictive content.
- **The autoregressive term is what carries the DL family.** Moving from DL(6) to ADL(1,6)
  cut MAPE from 3.64% to 1.49% and roughly halved RMSE. Further lags bought almost nothing.
- **Residual autocorrelation is structural, not fixable.** Every VAR specification rejects
  Portmanteau and ARCH-LM at lags that are multiples of 12. Impulse dummies and different lag
  orders did not remove the pattern — it is consistent with the MA(11) structure mechanically
  induced by the year-over-year inflation transform. Estimators stay consistent, so point
  forecasts and RMSE comparisons remain valid, but inference on individual coefficients and
  Granger causality tests should be read with caution.
- **Ljung-Box rejects white-noise residuals for both ARIMA and ARIMAX** (p = 8.7e-05 and
  1.0e-06), so neither fully captures the dynamics of the series.

---

## Running the project

**Stage 1 — Python.** Optional. Requires `pandas`, `numpy`, `matplotlib`, `openpyxl` (for the
TIIE `.xlsx`), and the two microdata files downloaded into `Data/` as described in
[Getting the survey microdata](#getting-the-survey-microdata). Run `Cleaning.ipynb` top to bottom
from the repository root; it overwrites `Data/DATOS.csv`. **Skip this if you just want to
reproduce the models** — `DATOS.csv` is committed, so you can go straight to Stage 2 with no
downloads at all.

**Stage 2 — R.** From the repository root (paths in the script are repo-relative, so do not
`setwd` elsewhere):

```bash
Rscript Pipeline.R
```

Section 0 installs any missing packages from CRAN on first run. Expect a long runtime: the
script fits four independent rolling windows of 100 steps each, and the SARIMA and VAR loops
refit a full model at every step.

Full discussion, figures and the econometric argument behind each specification are in
`Reporte_Eco2.odt`.
