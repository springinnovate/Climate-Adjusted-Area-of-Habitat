# Toy model: the habitat pipeline on simulated data

This folder runs the **production species-habitat pipeline** (`../base_code.R`) from start to finish on a small **simulated world**. The world has made-up climate, land cover, occurrence points and range polygons. The real inputs live on the Princeton cluster; this lets you watch the actual code work on a laptop in about a minute.

`run_toy_model.R` is a **copy of `base_code.R`**. Every edit is marked `# TOY CHANGE` (there are seven). Three of them change what's computed:
- **Four 2100 scenarios instead of two:** BAU, nature protection, reforestation and bioenergy.
- **Only the overall effect of each scenario.** Production also splits each scenario into a land-use-only and a climate-only effect; the toy leaves that out.
- **No dispersal variants.** Production also reports every result within the strict IUCN range and within a dispersal buffer (columns ending `_strict` and `_taxa`); the toy uses only the buffered range.

The toy inputs use the **same file names and folder layout** as the cluster data, so the production code reads them unchanged.

## Quick start
In R or a terminal, from this folder:

```
Rscript make_toy_data.R      # optional: Data/ is already generated (seed 42)
Rscript run_toy_model.R      # the production pipeline, ~40 s
Rscript plot_toy_results.R   # figures + checks
```

**R packages:** `sp raster sf terra data.table stringr MASS tidyr dplyr dismo`, plus `rJava` if you have Java.

### With or without Java
Production fits Maxent with `dismo::maxent()`, which needs a Java JDK, `rJava` and `maxent.jar` (recent dismo versions include the jar).

- **Java works:** the script fits and predicts Maxent exactly as production does. It also saves the fitted models and predictions to `saved_maxent/`.
- **No Java:** the script detects this automatically. It **loads the saved models and predictions from `saved_maxent/`** and runs everything after Maxent as normal: habitat, AOH and the four scenarios.
  - A saved Maxent model can't make new predictions without Java, which is why the predictions are saved too.
  - You can still open the model with `readRDS("saved_maxent/Toyus_sylvaticus/maxent_model.rds")` and inspect `@results` (AUC, variable contributions) and `@lambdas`. `dismo` needs to be installed; it installs fine without Java.
  - Results from the saved files are **identical** to a live Java run. This was tested: every output file is byte-identical.
- To force the no-Java path: `TOY_FORCE_NO_JAVA=1 Rscript run_toy_model.R`

## The simulated world (`make_toy_data.R`)
- **Grid:** 200 × 200 cells at 5 km, equal-area. **One pixel = 25 km²**, so summed AOH × 25 = km².
- **Land:** one continent split into two "countries", plus a tiny fake "Antarctica" polygon so production's Antarctica filter has something to remove.
- **Current climate:** the same 4 layers as production:
  - `mean_temp`: cooler to the north and at altitude
  - `temp_range`: larger inland
  - `mean_precip`: wetter in the west
  - `cdd` (dry days): inversely related to precipitation
- **Land cover:** the fraction of each pixel in 6 classes (forest, shrubland, grassland, wetland, arable, urban), adding to 1. There are four "cities" with urban cover around them.
- **2100 scenarios:**

  | | Climate | Land use |
  |---|---|---|
  | 1 = BAU | +3 °C (more in the north), −10% precipitation, +15% dry days | 20–60% of forest and grassland converted to arable/urban, most near cities |
  | 2 = Nature protection | +1.5 °C, −3% precipitation, +5% dry days | 5–15% converted, plus a protected block in the west where half the arable land returns to forest |
  | 3 = Reforestation | +2 °C, −5% precipitation, +8% dry days | 10–50% of grassland, shrubland and arable planted to forest, most in the wetter west |
  | 4 = Bioenergy | +1.5 °C, −3% precipitation, +5% dry days | 15–50% of forest, grassland and shrubland cleared for energy crops (arable), most in the warm south |

  Reforestation and bioenergy are two ways of limiting warming that use land in opposite directions.

- **3 species**, all in the `bird`/`summer` group:

  | Species | Niche (temp, precip) | IUCN-style habitat scores |
  |---|---|---|
  | *Toyus sylvaticus*, forest specialist | 14 ± 2.5 °C, 1350 ± 300 mm | forest 2, shrubland 0.5, wetland 0.5 |
  | *Toyus campestris*, open-country generalist | 19 ± 5 °C, 800 ± 400 mm | grassland 2, shrubland 1, arable 1, urban 0.5 |
  | *Toyus palustris*, wetland specialist | 12 ± 3 °C, 1150 ± 280 mm | wetland 2, forest 0.5, grassland 0.5 |

  Production recodes 0.5 (marginal) → 0 and 2 (major) → 1, so these exercise that step.
- **For each species:**
  - **Range polygon** (`_500.shp`, standing in for the buffered IUCN range): the largest area where true suitability > 0.3, buffered by 150 km. This is the modelling extent.
  - **Occurrences:** 300 points drawn in proportion to true AOH × a sampling-bias surface (more records near cities). The same bias surface is the `pseudos` raster production uses to draw background points.
- **`Data/truth/`** holds the true simulated niche of each species. The model never sees it; it's only used to check how well Maxent recovers the niche.

## How the files map to the model-overview slide
| Slide box | Toy file in `Data/` | Code (`run_toy_model.R`) |
|---|---|---|
| GBIF occurrences | `bird_summer_csvs3/<spp>.csv` | `gbifOccs` |
| IUCN range extent | `bird_summer_csvs3/<spp>_500.shp` | `subSF` |
| Current climate layers | `currentClimate_ipcc.tif` | `climStack` |
| Current proportional land cover | `gcam_base_iucn_v2.tif`, `lulc_names.csv` | `esa_layers` |
| Habitat affinity scores | `iucn_bird_matrix_updated.csv` | `habitatMatrix` |
| *(not on slide)* background / bias | `pseudos_bird_summer.tif` | `pseudo_raster` → `pseudos_c` |
| Maxent model object | `saved_maxent/<spp>/maxent_model.rds` | `myModel` |
| Current bioclimatic range | (output) | `current_climate` |
| Scenario climate layers | `climate prep input/clim_<scenario>_2100.tif` (4 files) | `scen_climate_layers` |
| Scenario proportional land cover | `land prep input/<scenario>/iucn_lulc_<scenario>_2100.tif` (4 files) | `scenario_layers` |
| Current / scenario habitat suitability | (output) | `current_esa`, `scenario_habitat_maps` |
| Current / scenario AOH | (output) | `current_esa * current_climate`, `full_scen_map` |

## Outputs
For each species, in `Results/2100/bird_summer/Species/<spp>/` (same as production):
- `base_maps.tif` and `scenario_1.tif` … `scenario_4.tif`: the rasters. Layer order is listed at the top of `plot_toy_results.R`.
- `resultDF.csv`: Maxent's own results table (AUC, variable contributions, thresholds).
- `range_change_0.csv`: one row of summed values in pixel units (× 25 = km²):

| Column | Meaning |
|---|---|
| `current_bioclim`, `current_habitat`, `current_aoh` | Today: climate suitability, habitat suitability, and AOH (= their product) |
| `scenario_k_aoh` | 2100 AOH under scenario *k*'s climate **and** land use. *k* = 1 BAU, 2 nature protection, 3 reforestation, 4 bioenergy |

The change for a scenario is `scenario_k_aoh − current_aoh`.

`plot_toy_results.R` also writes:
- `Figures/<spp>.png`: an 8-panel figure for each species. The top row walks through the slide (true niche, Maxent range, habitat, current AOH); the bottom row maps the change in AOH under each scenario
- `Figures/aoh_summary.png`
- `Results/summary_all_species.csv`, with AOH in km² and how well Maxent matched the true niche

## What the toy run shows
| Species | Current AOH | 2100 BAU | Nature protection | Reforestation | Bioenergy |
|---|---|---|---|---|---|
| Forest specialist | 79,000 km² | 54,000 (−32%) | 76,000 (−4%) | 94,000 (+18%) | 53,000 (−33%) |
| Open-country generalist | 87,000 km² | 111,000 (+28%) | 99,000 (+14%) | 71,000 (−18%) | 120,000 (+38%) |
| Wetland specialist | 11,000 km² | 7,800 (−29%) | 9,700 (−12%) | 9,200 (−17%) | 9,700 (−12%) |

- **The two mitigation routes have opposite winners.** Reforestation is the best scenario for the forest specialist and the worst for the open-country species. Bioenergy is the reverse: the forest specialist does as badly as under BAU, despite much less warming.
- **Nature protection** is the only scenario that does reasonably well for all three species.
- **Wetland specialist:** no scenario changes wetland, so only climate matters. Bioenergy and nature protection have the same climate, so they give the same answer, and BAU (the most warming) is worst.
- **Maxent recovers the simulated niche well** (rank correlation 0.81–0.89 inside the buffer). But it puts a lot of weight on `temp_range`, which the species doesn't respond to but which happens to correlate with the true range. That's why there's a "hole" in the forest specialist's predicted range. It's a realistic example of Maxent picking up correlated predictors.

## Notes on the production code that the toy run brings out
- **Scenario layers aren't masked to land.** Production masks *current* climate and habitat to land with `countries_iso3.shp`, but not the *scenario* climate or land-cover layers. If a scenario raster has values over the sea, those pixels inside the buffer add to scenario AOH. In an earlier toy version they did, and scenario AOH came out inflated. The toy rasters are now empty over the sea, like the real inputs should be. It's worth confirming that the real scenario files are too.
- **Errors are hidden.** `try(processSpecies(...))` hides errors, so a species that fails just has no output folder. Check that every species has a `range_change_0.csv`; `plot_toy_results.R` does this for the toy run.
- **Occurrences aren't clipped.** Maxent is trained on all occurrence points. The buffered polygon only limits where **background** points are drawn and where predictions are made.
