# v0.5.1

* The Docker image is now published as `ghcr.io/usda-ars-gbru/guidemaker` for `linux/amd64` and `linux/arm64`. `guidemaker-avx` is still updated for now but is deprecated and will be removed in a later release. `guidemaker-nonavx` has been removed.
* The image does not require AVX. It uses the portable `nmslib` build, as does a standard `pip install`. The README previously said otherwise. Compiling `nmslib` with AVX2 gives only a few percent in published tests, so one portable image is published.
* Raised the minimum `biopython` to 1.88, which includes the fixes for CVE-2025-68463 (`Bio.Entrez` XXE, fixed in 1.87) and a NEXUS parsing security fix. GuideMaker does not use either module, but a higher minimum keeps scanners from flagging older allowed versions.
* Added a Bioconda recipe (`bioconda/meta.yaml`) for the maintainers to submit to `bioconda-recipes`.

# v0.5.0

This release removes the external bedtools dependency, requires Python 3.11 or later and NumPy 2, replaces the Docker images with a single patched image, and addresses several known CVEs in the container image and Python dependencies.

## Dependencies
* **Removed the bedtools / pybedtools dependency.** Finding features near guides now uses a vectorized NumPy window search, and GFF/GTF annotation files are parsed with `pyranges`. No external `bedtools` or `sortBed` binary is needed, and `pybedtools` is gone from `pyproject.toml`, `environment.yml` and the CLI.
* Python 3.11 or later is now required. The Docker image uses Python 3.12 (the previous image's conda environment was Python 3.7).
* NumPy 2 (`numpy>=2.0,<3`) with `pandas>=2.2.2,<2.3`.
* Security floors for `pyarrow>=26.0.1` and `pillow>=12`. The Docker image installs both from conda-forge so they link a shared Brotli 1.2.1 and libwebp instead of bundled older copies (CVE-2026-111497, CVE-2023-4863). `libnghttp2>=1.57.0` is also required (CVE-2023-44487).
* `pytest`, `pytest-cov` and `pdoc3` are no longer runtime dependencies. They are in a new `dev` extra: `pip install ".[dev]"`.
* Removed the unneeded `importlib-resources` and `jsonschema` requirements. Resource lookup uses the standard library `importlib.resources`.
* `environment.yml` now holds only Python, NumPy, pandas and the security-floor packages, and uses only conda-forge. Everything else, including `pyranges`, comes from `pyproject.toml`. The `bioconda` channel is no longer used.
* Fixed the `setuptools-scm` configuration (`[tool.setuptools_scm]`). Builds previously reported version 0.0.0. `guidemaker/_version.py` is now generated at build time and no longer tracked in git.

## Docker and CI
* Replaced the `avx` and `nonavx` Dockerfiles with a single multi-stage `docker-images/Dockerfile`. A Miniforge build stage creates the environment and only `/env` and the app are copied into a patched `ubuntu:24.04` runtime image. The runtime image has no base conda, runs as a non-root user (`guidemaker`, uid 10001), and has a health check.
* `docker-images/check_deps.py` runs at the end of the build and fails it if a vulnerable pyarrow, Pillow or Brotli is present.
* The 500 MB upload limit set in the old Dockerfiles is not in the new one, so Streamlit's default upload limit applies.
* Added a `.dockerignore`, which cuts `/app` in the image from about 100 MB to 14 MB.
* Added a `.trivyignore` for CVE-2025-47273. Trivy reads pip's vendored-library list as setuptools 70.3.0, but the installed setuptools is 84.2.1 and pip vendors only `pkg_resources`.
* New `Build and scan image` workflow builds the image and runs Trivy. It fails if CVE-2026-111497, CVE-2023-44487 or CVE-2023-4863 appear, or if an old Brotli decoder is found.
* The image version is passed in with `--build-arg GUIDEMAKER_VERSION`, computed from `git describe`, because `.git` is not in the build context.
* Removed the unused AWS deploy workflow. Updated GitHub Actions to current major versions.

## Web app
* The Streamlit app shows the GuideMaker version at the bottom of the page.
* Fixed `guidemaker -h` and `guidemaker.WEB_APP` pointing to `guidemaker/data/app.py`; the app is `guidemaker/app.py`.
* Fixed security findings F-01 to F-08:
    * restriction enzyme tags are validated and raw stderr is no longer shown
    * results and uploaded genomes use per-session files and directories
    * accession identifiers are sanitized and paths are checked
    * ambiguous DNA in restriction enzymes is capped at 256 combinations
    * decompressed genomes are limited to 500 MB (`get_fastas`)

## Bug fixes
* Fixed the exclusion mask logic, which used `|` where `&` was intended.
* NMSLIB nearest-neighbor hits are now resolved against the deduplicated target list.
* Fixed an index alignment bug in the guide table, and guides with ambiguous nucleotides are now filtered out of Doench efficiency scoring.
* Removed a leftover `pdb.set_trace()` from `doench_featurization.py`.

## Docs
* Documentation moved from pdoc to MkDocs, published with GitHub Pages.
* Rewrote the README install instructions: Python 3.11 or later, current dependencies, Docker usage with a mounted data folder, building the image, and the `dev` extra for tests.

# v0.4.2

Fixed a bug where calulating Doench efficiency scores raised an error if there was an 'N' in the first three nucleotides past the PAM in the flanking genomic sequence.  Guidemaker now removes those guides from consideration and reports it as a warning if the flag `--doench_efficiency_score` is used.

# v0.4.1

* Changed how Guidemaker handles DNA sequences that are soft-masked with lowercase letters. The new behavior unmasks all 
    sequences and finds guide candidates (and filters them for distance) against the entire sequence.  It also fixes a key value error in computing the Doench efficiency scores when mixed case sequences were used. Previously, guides were only identified in regions where the PAM was all capitalized and edit distance was different if the case was different (a capitalized and lowercase guide were not considered the same).
* Dockerfiles now have more version information
* GitHub build actions were improved

# v0.4.0

*  changed the cli flag `--filter_by_locus` to `--filter_by_attribute`  and added the flag `--attribute_key` so that keys other than the addribute key "locus_tag" can be filtered.
*  Changed the cli to add `--raw_output_only`. This option allows the user to just get the guides that meet LSR and distance criteria without doing any parsing of the genome annotation files.
*  updated caching for Streamlit 1.26
*  updated GC and position methods for Biopython 1.8.1
*  replaced append methods with concat methods for Pandas 2.1.1
*  output data is now gzipped
*  updated Dockerfile to use Minimamba base image
*  Updates to Python dependencies

