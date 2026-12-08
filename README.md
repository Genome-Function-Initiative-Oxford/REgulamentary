# REgulamentary: de novo genome-wide annotation of cis-regulatory elements
### Enhancer, Promoter, and CTCF

***
## Getting started
REgulamentary can be run using the __re__ conda environment, please follow the installation instruction detailed below. In doing so, the anlaysis is highly reproducible. 

### Installation instructions for conda environment

#### 1. Clone the repository
```
git clone git@github.com:Genome-Function-Initiative-Oxford/REgulamentary.git
cd REgulamentary
```

#### 2. Install anaconda
Check if [Anaconda](https://www.anaconda.com), [Miniconda](https://docs.conda.io/en/latest/miniconda.html), or [Mambaforge](https://mamba.readthedocs.io/en/latest/installation.html) is installed, using:
```
which conda
```   
If installed, the output should be:
```
~/anaconda3/condabin/conda
```
If [Anaconda](https://www.anaconda.com), [Miniconda](https://docs.conda.io/en/latest/miniconda.html), or [Mambaforge](https://mamba.readthedocs.io/en/latest/installation.html) is not installed, we recommend to install [Mambaforge](https://mamba.readthedocs.io/en/latest/installation.html), since it has already integrated mamba for a fast and parallelisable installation.   


Download [Mambaforge](https://mamba.readthedocs.io/en/latest/installation.html) ([Anaconda](https://www.anaconda.com) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html)):
```
wget https://github.com/conda-forge/miniforge/releases/latest/download/Mambaforge-Linux-x86_64.sh
```
- Run the installer as follows, and follow the on-screen commands.
```
sh Mambaforge-Linux-x86_64.sh
``` 
#### 3. Create Anaconda environment
Activate the conda 'base' environment (if not active): 
```
conda activate base
```

There are two ways to create the conda env upstream environment:
1) Using mamba (if [Mambaforge](https://mamba.readthedocs.io/en/latest/installation.html) was installed), and follow the on screen instructions:
```
mamba env create --file=envs/re.yml
```
2) Using conda, and follow the on screen instructions.
```
conda env create --file=envs/re.yml
```

#### 4. Activate the environment
Now, the upstream environment is created it needs to be activated: 
```
conda activate re
```
You can then use all of our upstream pipelines using this environment, enjoy!

### Environment installation note
REgulamentary has been successfully tested for the following operating systems: Ubuntu, CentOS, macOS (Intel CPU), and Windows. Unfortunately, it is not possible to install on macOS with M CPUs at the moment. 
For any error in the installation step, please open an [issue](https://github.com/Genome-Function-Initiative-Oxford/REgulamentary/issues) so we can give a general solution for users.

### Reproducibility :repeat:
If required for publication, package versions within the environment can be exported as follows:
```
conda env export > re_environment_versions.yml
```

***

## Running REgulamentary

### 1. Configure
Copy the template and fill in your paths:
```
cp config/analysis.yaml config/my_analysis.yaml
```
For each of `ATAC`, `H3K4me1`, `H3K4me3`, `H3K27ac` and `CTCF` the config takes a `bam`, a `bigwig` and `peaks`:
- `bam` and `bigwig` are required for the four histone/CTCF marks.
- `peaks` can be a LanceOtron output (filtered on `overall_peak_score >= lanceotron_threshold`), a MACS3 narrowPeak/broadPeak or a plain BED.
- Set `peaks: "none"` to let REgulamentary call the peaks itself with `peak_calling.caller`: **MACS3** (default, called from the `bam`) or **LanceOtron** (called from the `bigwig`). For example, providing only the ATAC `bam` is enough to start from ATAC-seq reads.

Other options: `genome` (`hg38` or `mm39`; selects blacklist, TSS annotation and MACS3 genome size), `peak_calling.macs3_params`, an optional `extra` track (e.g. Pol II or a TF) used to annotate activity, the `compute_matrix` flanks and the `metaplot` title/colour cap. `config/endothelial-cell-of-umbilical-vein.yaml` is a filled-in example.

### 2. Run
From the repository folder:
```
conda activate re
snakemake --configfile=config/my_analysis.yaml --cores 8
```
Add `-n` for a dry run. `submit.sh` is an example SLURM submission script.

### 3. Outputs
Everything is written to `<analysis_name>/`. Peaks (`00_peaks/`) and read counts (`00_read_count/`) are shared. The analysis is then run on three candidate region sets: `ATAC/` (ATAC peaks), `CTCF/` (CTCF peaks) and `merge/` (their union). Each set has:

| folder | content |
|---|---|
| `01_union_peaks` … `04_sort_regions` | candidate regions, blacklist-filtered and sorted by H3K4me1 − H3K4me3 |
| `05_compute_matrix` | deepTools matrices around each region |
| `06_active_elements` | regions overlapping the extra track peaks (only with an `extra` track) |
| `08_REgulamentary/mlv_REgulamentary.csv` | **main result**: one row per region with `RE` (Enhancer, Promoter, CTCF, Enhancer/CTCF, Promoter/CTCF, Not assigned), `TSS_RE` (TSS/CTCF-overlap-based annotation), `Activity_H3K27ac`, optional `Activity_intersect`, and per-mark AUCs and ranks |
| `09_metaplot` | `metaplot_re.pdf` (profiles and heatmaps per class) and the underlying `matrix.csv` |

The previous version of the pipeline (and its configuration format) is available on the `v1` branch.

***

### Pipeline updates :construction:
If any changes are made to REgulamentary workflow, it is possible to update the repository by entering the main folder and pulling the update using:
   ```
   # Enter the main folder
   cd REgulamentary

   # Pull updates
   git pull           
   ```
Alternatively, remove the cloned repository and then re-clone the repository as described above.   
Warning: use rm carefully!

```
rm -rf REgulamentary
``` 
<hr>

### :warning: Warning for University of Oxford CCB users :warning:
When using this repository, use the default terminal and __do not__ load any module in the server (if logged-in).

***

### Contact us
If you have any suggestions, spot any errors, or have any questions regarding REgulamentary, please do no hesitate to contact us anytime.   

:email: &emsp; [<simone.riva@imm.ox.ac.uk>](simone.riva@imm.ox.ac.uk)


