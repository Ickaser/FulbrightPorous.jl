[![](https://zenodo.org/badge/DOI/10.5281/zenodo.22101518.svg)](https://doi.org/10.5281/zenodo.22101518)


# FulbrightPorous

This code base uses the [Julia Language](https://julialang.org/) and
[DrWatson](https://juliadynamics.github.io/DrWatson.jl/stable/)
to make a reproducible scientific project named
> FulbrightPorous

This work builds on [LyoPronto.jl](https://github.com/LyoHUB/LyoPronto.jl) to develop and provide a new model for the primary drying step of pharmaceutical lyophilization. The scientific manuscript can be found on [arXiv](https://arxiv.org/abs/2610.01851), and this repository can be cited with the above Zenodo DOI.

## Running the code

To run the Julia code in this repository, download it, then navigate to the folder and start a Julia process with
```sh
julia --project=.
```
to activate the Julia project; the following Julia line will then install all the dependencies used to execute this code:
```julia
import Pkg; Pkg.instantiate()
```

You can then finish loading code by doing
```julia
using FulbrightPorous
```
With a couple exceptions, this will load all of the Julia packages needed to execute the scripts; the FulbrightPorous module reexports many of these (including e.g. LyoPronto, Plots, DrWatson, Optim...)

Except as mentioned below, the scripts in this repository are each freestanding, so after installing and loading the code you can run each script with 
```julia
include("scripts/[filename].jl]")
```
which will save all the result plots to the `plots/` directory,
but it may be more instructive to walk through the script in VSCode
and execute each step of the analysis one code block at a time (using the Julia VSCode extension).

## Repository Structure
This data and code repository is structured as a Julia project. 

- `Project.toml` lists all the direct dependencies of this code.
- `Manifest.toml` records the verions of all the direct and indirect dependencies used to run this code.
- `src/` contains code which is used in common across multiple scripts.

- `scripts/` contains analysis scripts which produce final plots.
  - `scripts/simtra_sucrose.jl` analyzes process data for the BSA + sucrose formulation of [Srinivasan et al., 2023](https://doi.org/10.1016/j.ijpharm.2022.122417), section 6.1 of the article
  - `scripts/simtra_sucrose_sensitivity.jl` runs a subsequent sensitivity analysis, shown in Appendix B of the article (depends on outputs of `simtra_sucrose.jl`)
  - `scripts/kosir_dextran.jl` analyzes process data from [Košir et al., 2024](https://doi.org/10.1016/j.xphs.2024.12.020), section 6.2 of the article
  - `scripts/kv.jl` reads and analyzes gravimetric data for determining $K_v$ for new set of experiments. Run this before the `fulbright_*.jl` scripts.
  - `scripts/fulbright_dextran.jl` analyzes newly-gathered experimental data, depends on outputs of `kv.jl`, section 6.3 of the article
  - `scripts/fulbright_sucrose.jl` analyzes newly-gathered experimental data, depends on outputs of `kv.jl`, section 6.4 of the article
  - `scripts/illustrations.jl` generates a variety of figures used in either presentations or the journal article.
  - `scripts/image_merger.jl` combines sequential sets of SEM images into a large vertical composite spanning the height of a cake.
  - `scripts/rate_constant.jl` depends on outputs of `fulbright_sucrose.jl` and `simtra_sucrose.jl` and compares the fitted microcollapse rate constant for several sets of experiments.
  - `scripts/momic_check.jl` generates a figure to demonstrate the validity of using an interpolative closure for moments of the pore size distribution (hence MOMIC, Method of Moments with Interpolative Closure) 

  - `scripts/simtra_mannitol.jl` analyzes process data for the BSA + mannitol formulation of [Srinivasan et al., 2023](https://doi.org/10.1016/j.ijpharm.2022.122417), not discussed in this article
  - `scripts/fulbright_mannitol.jl` analyzes newly-gathered experimental data, depends on outputs of `kv.jl`. Not reported in the article
  - `scripts/SURF_exploring.jl` analyzes experimental data not discussed or reported in the article
  - `scripts/fissore_exploring.jl` analyzes experimental data from [Fissore et al., 2015](https://doi.org/10.3390/pr3020406), not discussed in this article

- `data/` contains experimental data, whether gathered myself or from literature. 
  `data/exp_pro/` is used to store outputs for many of the scripts in `scripts/`, while `data/exp_raw/` contains raw data.
  - `data/exp_raw/Fulbright2025` is new experimental data gathered at PoliTo during my Fulbright grant in 2025. Each lyophilization cycle has the process data (`*.csv`) recorded by the MicroFD lyophilizer, as well as metadata about the cycle (`*.yaml`), with the filename indicating the date of the experiment.
    - The vial numbering used within a batch is 1 for centermost vial, 2-7 for the 6-vial middle ring around center, and 8-19 for the 12-vial outer hexagon.
    - `data/exp_raw/Fulbright2025/Fulbright_SEM_batch*` are subfolders with batches of SEM images. 
      - Batch 1 was mostly exploratory; its subfolders indicate the cycle rundate and the specific vial number from the batch used for each collection of SEM images.
      - Data from Batches 2-5 are used in the manuscript. The mapping from batch number and SEM sample number to run data and vial number within batch are given by `Fulbright2025/SEM_lyo_conditions.csv`.
    - `data/exp_raw/Fulbright2025/merged_SEM` gives stitched-together SEM images generated by `scripts/image_merger.jl`.
  - `data/exp_raw/Simtra_Sucrose` contains cycle data for Formulation 1 (BSA + sucrose) in [Srinivasan et al., 2023](https://doi.org/10.1016/j.ijpharm.2022.122417), as analyzed in `scripts/simtra_sucrose.jl`. The files as received from Dr. Srinivasan are Excel workbooks; relevant process data columns were transferred to a single sheet and saved as `.csv` files. The contained README indicates the mapping from original filenames (`Cycle 1, .... .xlsx`) to reported numbers in the article (new filenames `Suc_Cycle1.csv`)
  - `data/exp_raw/Simtra_Mannitol` contains cycle data for Formulation 2 (BSA + mannitol) in [Srinivasan et al., 2023](https://doi.org/10.1016/j.ijpharm.2022.122417), as analyzed in `scripts/simtra_mannitol.jl`. The files as received from Dr. Srinivasan are Excel workbooks; relevant process data columns were transferred to a single sheet and saved as `.csv` files. 
  - `data/exp_raw/Fissore2015` contains cycle data from [Fissore et al., 2015](https://doi.org/10.3390/pr3020406), analyzed in `scripts/fissore_exploring.jl`
  - `data/exp_raw/Kosir_et_al_2024` contains data extracted using WebPlotDigitizer from [Košir et al., 2024](https://doi.org/10.1016/j.xphs.2024.12.020), with a local `Kosir_et_al_2024/README.txt` giving some more details on which data from which figures were extracted.
  - `data/exp_raw/SURF2024` contains cycle data gathered by Anna Huang at Purdue University in the LyoHUB lab during the 2024 SURF program. Each lyophilization cycle has the process data (`*.csv`) recorded by the MicroFD lyophilizer, as well as metadata about the cycle (`*.yaml`), with the filename indicating the date of the experiment.

- `plots/` is a destination folder for all result plots generated by `scripts/*.jl` scripts.

# License

The code here, in the folders `src/` and `scripts/`, is licensed under the MIT license. Data analyzed for this manuscript are provided in `data/`, and are licensed under a CC-BY-4.0 license.