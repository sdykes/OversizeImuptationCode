# Oversize Mass Proportion Imputation

Calculates the true (mass-weighted) proportion of oversize fruit per batch for the
2026 season, correcting for the understatement caused by how fruit is sampled at
tipping, and imputing a diameter distribution for batches packed at sites that
don't produce raw sizer data.

## Background

Packout is defined as `Grade 1 kg / Input kg`. Oversize fruit (equatorial diameter
> 71.8mm) is unusually prevalent in the 2026 season, but the sampling method at
tipping understates it. A more accurate estimate comes from treating each batch's
fruit diameter as normally distributed and calculating `P(diameter > 71.8mm)`
directly - but this gives an **apple count** probability, not a **mass**
proportion, since oversize fruit is disproportionately heavy. Converting between
the two requires a diameter→mass regression fitted on individual fruit
measurements.

The compounding problem: only one of Rockit's four packsites produces per-fruit
sizer data. Batches packed elsewhere have no directly measured diameter
distribution and need one imputed from related batches.

## What this script does

1. **Pulls batch metadata** from SQL Server (`ma_Grader_BatchV`) - grower,
   orchard, RPIN, packing/production site, input mass, per batch.
2. **Pulls per-batch size statistics** from Snowflake (`STG_COMPAC_BATCH`) - mean
   and SD of diameter, mass, volume, and elongation, for batches that were sized
   at the instrumented packsite.
3. **Pulls a large sample of individual fruit** (diameter, mass pairs) from the
   current season and fits a power-law regression, `MASS ~ k * EQ^b`, used to
   convert a diameter distribution into a mass distribution.
4. **Imputes a diameter distribution** for batches with no direct size data, via
   a fallback hierarchy: **Batch → Production site (within RPIN/Orchard) →
   Orchard (within RPIN) → Population**. Each level pools batches by
   `InputKgs`-weighted mean and a *correctly pooled* standard deviation (see
   below), and the finest available level is used per batch.
5. **Computes the oversize proportion** for every batch - both the simple
   count-based tail probability (`pnorm`) and the mass-weighted proportion
   (integrating the diameter→mass regression over the batch's own, real or
   imputed, diameter distribution).

## Output

`OSProp` - one row per batch:

| Column | Meaning |
|---|---|
| `MEAN_EQ`, `SD_EQ` | Diameter distribution used (measured or imputed) |
| `Level` | Provenance: `Batch`, `Production site`, `Orchard`, or `Population` |
| `OversizeProp` | Count-based oversize probability (`pnorm` tail) |
| `OS_mass_prop` | Mass-weighted oversize proportion - the corrected figure |

## Requirements

- R packages: `tidyverse`, `DBI`, `odbc`
- Environment variables (SQL Server / Azure):
  `AZURE_SERVER`, `AZURE_DATABASE`, `AZURE_UID`, `AZURE_PWD`
- Environment variables (Snowflake, RSA/JWT auth):
  `SNOWFLAKE_SERVER`, `SNOWFLAKE_WHOUSE`, `SNOWFLAKE_UID`,
  `SNOWFLAKE_KEY_PATH`, `SNOWFLAKE_KEY_PWD`

## Key implementation notes

- **`OS_CUTOFF` (71.8mm) is a single named constant.** Earlier versions had this
  hardcoded separately in two places with different values (71.8 vs 71.9) -
  everything now references the one constant.
- **Pooled SD uses the law of total variance**, not a plain weighted average of
  batch SDs: `Var(pooled) = E[within-batch variance] + Var(batch means)`. A
  naive weighted average of SDs ignores the second term and understates spread
  at every fallback level, which would understate the oversize tail again -
  defeating the purpose of the correction.
- **Known approximation:** each fallback level treats the pooled batches as a
  single normal distribution. This is exact when batches being pooled have
  similar mean diameters, but a genuine mixture of differently-sized batches
  isn't itself normal, and its true tail mass can differ from a single normal
  fitted to the same combined mean/variance. This matters more at coarser
  levels (Orchard, Population) and for aggregates built from few batches -
  direct batch-level measurement is always preferred and used whenever
  available.
- The diameter→mass regression (`fit_pow`) is refit each run from a 1,000,000-row
  sample of the current season's data - re-check this if the diameter/mass
  relationship might have shifted materially season to season.

## Suggested follow-ups

- Flag `Level`s built from very few batches (e.g. `n_batches < 3`) as
  lower-confidence rather than treating them the same as well-supported
  aggregates.
- If reporting downstream (e.g. defect load correction), confirm the batch set
  used here matches the batch set used in that pipeline - a mismatch in batch
  coverage between this output and a downstream join was the source of a
  previous reconciliation bug.
