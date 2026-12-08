# ZECMIP AMOC

AMOC workflow by David Hohn. Cite it using [`CITATION.cff`](CITATION.cff)
and cite ESMValTool and the CMIP6 input datasets using the reference run's
citation links.

Atlantic meridional overturning circulation (AMOC) for eight CMIP6/ZECMIP
models. The [ESMValCore 2.15.0 AMOC derivation](https://github.com/ESMValGroup/ESMValCore/blob/v2.15.0/esmvalcore/preprocessor/_derive/amoc.py)
uses the ocean overturning streamfunction (`msftmz` or `msftyz`). The recipe
converts AMOC to Tg s⁻¹ and applies a 132-month rolling mean. The diagnostic aligns
the parent and zero-emissions branch experiments and produces individual
plots, a combined plot normalized to the change from −50 years to branching,
and a table of 20-year centered means at −50, 0 and +50 years.

## Use the saved results

Open [`reference-run/index.html`](reference-run/index.html) locally for the
plots and citation links. The run also includes:

- `reference-run/work/plot_onebyone/my_time_series/`: one NetCDF4 per model,
  with the parent, branch and concatenated series.
- [`reference-run/plots/table/my_time_series/table.txt`](reference-run/plots/table/my_time_series/table.txt):
  the AMOC table.
- `reference-run/preproc/`: the input series and provenance for all three
  diagnostics; `reference-run/run/`: the original and filled recipes.

The NetCDF license attributes and the report's data citations apply to
the derived data. See the [CMIP6 terms of use](https://pcmdi.llnl.gov/CMIP6/TermsOfUse)
for attribution and share-alike requirements. This reference run uses
ESMValTool/ESMValCore 2.15.0; it is not a claim of bit-for-bit identity with
the 2023 run, whose software environment was not recorded.

## Install the environment

Run from the repository directory, with [Mamba](https://mamba.readthedocs.io/):

```sh
mamba env create -f environment.yml
mamba activate zecmip-amoc
```

HDF5 1.14.6 is pinned because one Apple Silicon HDF5 2.2.0 build crashed
while saving the CESM2 NetCDF4 file. `prov<3` matches the major version
used to generate the reference run.

## Rebuild from raw ESGF files

### 1. Enable ESGF and run ESMValTool

Merge the LiU index into `~/.config/intake-esgf/conf.yaml`. The default
indexes stay enabled; LiU finds the NorESM2-LM files:

```yaml
solr_indices:
  esg-dn1.nsc.liu.se: true
```

In the activated environment, run from this directory:

```sh
export ESMVALTOOL_CONFIG_DIR="$PWD/amoc-config"
mkdir -p "$ESMVALTOOL_CONFIG_DIR"
esmvaltool config copy data-intake-esgf.yml
esmvaltool run recipe_zecmip_time_amoc.yml \
  --output_dir="$PWD/amoc-output" --max_parallel_tasks=1 --run_diagnostic=False
```

ESMValTool automatically downloads missing data to `~/.esgf/`. Once the log
says **Successfully downloaded missing data**, continue even if GISS fails
in preprocessing with `DatasetInitError`. The [raw input list](raw-inputs.txt)
records the filenames and versions used in the reference run.

### 2. Fix the downloaded files in place

Run this in Bash. If intake-esgf uses a different cache, change `cache`.
This **overwrites the NorESM2-LM and CESM2 cached files** and invalidates
their ESGF checksums. GISS files are not changed.

```bash
(
set -eu
cache="$HOME/.esgf/CMIP6"
local_root="$PWD/amoc-local"
mkdir -p "$local_root"

while IFS= read -r entry; do
  rel=${entry#CMIP6/}
  file="$cache/$rel"
  case "$rel" in
    */NorESM2-LM/*|*/CESM2/*|*/GISS-E2-1-G/*|*/GISS-E2-1-G-CC/*)
      test -f "$file" || { printf 'Missing input: %s\n' "$file" >&2; exit 1; }
      ;;
    *) continue ;;
  esac
  case "$rel" in
    */NorESM2-LM/*)
      ncap2 -h -O -s 'where(sector == 32b) sector=0b;' "$file" "$file"
      if [[ "$rel" == */esm-1pct-brch-1000PgC/* ]]; then
        ncks -h -O -d strlen,0,499 "$file" "$file"
      fi
      ;;
    */CESM2/esm-1pct-brch-1000PgC/*_006801-011712.nc)
      ncap2 -h -O -s 'time(0)=24469.5' "$file" "$file"
      ;;
    */GISS-E2-1-G/1pctCO2/*)
      alias="${rel//GISS-E2-1-G/GISS-E2-1-G-CC}"
      mkdir -p "$local_root/$(dirname "$alias")"
      ln -sfn "$file" "$local_root/$alias"
      ;;
  esac
  mkdir -p "$local_root/$(dirname "$rel")"
  ln -sfn "$file" "$local_root/$rel"
done < raw-inputs.txt

cat > "$ESMVALTOOL_CONFIG_DIR/amoc-local.yml" <<EOF
projects:
  CMIP6:
    data:
      amoc_local:
        type: esmvalcore.io.local.LocalDataSource
        priority: 0
        rootpath: "$local_root"
        dirname_template: "*/*/{dataset}/{exp}/{ensemble}/{mip}/{short_name}/{grid}/*"
        filename_template: "*.nc"
EOF
)
```

- **NorESM2-LM:** Change the padding in `sector` from spaces to null bytes;
  trim the branch string dimension from 1107 to 500 to match the parent.
- **CESM2:** Align the first branch timestamp with the overlapping parent
  month (`24469.5` days since 0001-01-01). Data values and time bounds are unchanged.
- **GISS:** Link only the non-overlapping files listed in the manifest.
  Link the parent under both `GISS-E2-1-G` and `GISS-E2-1-G-CC`.

### 3. Run the full recipe

```sh
esmvaltool run recipe_zecmip_time_amoc.yml --search_data=quick \
  --output_dir="$PWD/amoc-output" --max_parallel_tasks=1
```

With `search_data=quick`, ESMValTool uses the local links first and downloads
other inputs as needed. The completed run report is under `amoc-output/`.
