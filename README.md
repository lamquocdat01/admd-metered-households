# How many metered households does an estimate of after-diversity maximum demand need?

Code, analysis plans and result files for the paper of this title by Dat Lam Quoc (FPT School of Business and Technology (FSB) - FPT University, Ho Chi Minh City, Vietnam).

The paper measures the error in mean after-diversity maximum demand (ADMD) and coincidence factor (CF) that arises when groups of customers are redrawn from one limited pool of smart meters, and tests whether existing intervals cover the true value.

## Contents
| Folder | Content |
|---|---|
| `plans/` | English translations of the analysis plans, with the SHA-256 hashes of the originals |
| `electricity/` | Data extraction, coverage runs with 1,000 and 50 draws, illustration with published designs |
| `half_pool/` | Half-pool test of the sizing rule on GoiEner |
| `additional/` | Later analyses: 100-400 draws, formula check, other winter, 30-minute data, no peak filter, disjoint groups, load research sample size, half-pool test on Low Carbon London |
| `cloud_seen/` | Cloud traces seen before the blind test (Azure, Google, Globus) |
| `cloud_blind/` | Blind test on the IBM and Alibaba traces |
| `paper/` | Scripts that turn the result files into the numbers, tables and figures of the paper; `number_trace.csv` links each printed number to a file, line and column |

No raw data are included.

## Reproduce the tables and figures (about one minute, no download)
Python 3.11.
```
python -m venv .venv
.venv/bin/pip install -r requirements.txt        # Windows: .venv\Scripts\pip
.venv/bin/python paper/code/make_numbers.py      # paper/tables/*.tex, paper/number_trace.csv
.venv/bin/python paper/code/figures.py           # paper/figures/Figure_*.pdf
.venv/bin/python additional/code/summary.py      # additional/results/T_*.csv from the stored repetitions
```
On Windows set `PYTHONUTF8=1` first.

## Repeat the simulations from the raw data
Install `requirements-full.txt`, set `ADMD_DATA` to a data folder outside the repository, and run from the repository root unless noted. Expect hours, not minutes, and about 5 GB of cache for the cloud traces.

| Data | Source |
|---|---|
| GoiEner smart meters data, version 1 (CC BY) | https://doi.org/10.5281/zenodo.7362094 |
| Low Carbon London, `LCL-FullData.zip` (CC BY) | https://data.london.gov.uk/dataset/smartmeter-energy-consumption-data-in-london-households-vqm0d |
| Azure Functions trace 2021 | https://github.com/Azure/AzurePublicDataset |
| Google cluster trace 2011 | https://github.com/google/cluster-data |
| Globus Compute dataset | https://doi.org/10.5281/zenodo.10044780 |
| IBM Cloud Code Engine traces, commit 06884363 | https://github.com/ubc-cirrus-lab/ibm-cloud-code-engine-traces |
| Alibaba cluster-trace-gpu-v2020 | https://github.com/alibaba/clusterdata |

**Electricity.** `$E` is `$ADMD_DATA/electricity`, `$A` is `$ADMD_DATA/additional`; create both.
```
python electricity/code/d1_goiener.py raw.tzst metadata.csv $E/goiener.npz     # writes goiener_2020.npz, goiener_2021.npz
python electricity/code/d3_filter.py $E/goiener_2021.npz $E/goi21.npz
python electricity/code/d2_lcl.py LCL-FullData.zip $E/lcl_w.npz
python electricity/code/v2_coverage.py check $E/goi21.npz
python electricity/code/v2_coverage.py run $E/goi21.npz goiener2122 electricity 7
python electricity/code/v2_coverage.py run $E/lcl_w.npz lcl1314 electricity 7
(cd electricity && python code/v3_summary.py)                                  # v2_all.csv, illustration
python half_pool/code/half_goiener.py check && python half_pool/code/half_goiener.py run
python additional/code/lcl_extract.py LCL-FullData.zip $A
python additional/code/extra.py check && python additional/code/extra.py a1 a6 a7 a8 a9
python additional/code/summary.py
```
**Cloud traces.** Folder layout expected by the loaders: `globus2024/`, `google2011/job_events/`, `azure2021/`, `alibaba_gpu2020/`.
```
python cloud_seen/code/v_coverage.py prep $ADMD_DATA $ADMD_DATA/cloud_seen/cache
python cloud_seen/code/v_fast.py prep $ADMD_DATA/cloud_seen/cache
python cloud_seen/code/v_coverage.py run $ADMD_DATA/cloud_seen/cache cloud_seen azure a 4      # each trace; quantity b: v_fast.py run
python cloud_blind/code/prep.py ali
python -I cloud_blind/code/prep.py ibmweek 1 week_1.pickle                                    # weeks 1-10, then ibmmerge
cd cloud_blind/code && python run.py gate azure a 2                                           # modes: gate, truth, indep, main, secondary, half
```
The IBM files are pickles. They are read with a restricted unpickler (`safe_unpickle.py`); do not load them with plain `pickle`.

## Names used in the files
- `goiener2122`: GoiEner winter 2021/22 (development set). `lcl1314`: Low Carbon London winter 2013/14 (confirmation set for 1,000 and 50 draws). `lcl1213`: one winter earlier.
- In `electricity/`, metric `a` = mean ADMD, `b` = 95th percentile of ADMD, `c` = CF. In the cloud folders, `a` = quantity P and `b` = quantity S of the paper.
- `cover_draw`, `cover_node`: coverage of the interval over draws. `cover_ij`: infinitesimal jackknife; `_fpc` or `jackfpc`: with finite population correction. `cover_boot`: bootstrap.
- `without_replacement`, `with_replacement`: how pools were drawn from the population. The paper uses the first.

## Changes made for this release
After the runs, comments, messages, column names and file names were translated into English, and machine paths were replaced by `ADMD_DATA`. The syntax trees of the original and released scripts were compared: apart from strings, translated names and paths, the statements are the same. From the released files, `make_numbers.py` rebuilds every number and table body of the paper without a difference.

## License
Code: MIT (see `LICENSE`). Result files and plans may be reused under CC BY 4.0. The data sets keep the licenses of their owners.
