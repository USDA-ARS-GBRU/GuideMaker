<h1 style="color: #FA4616" >GuideMaker</h1>

**GuideMaker: Software to design CRISPR-Cas guide RNA pools in non-model genomes** 🦠 🧬


[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.10215053.svg)](https://doi.org/10.5281/zenodo.10215053)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/guidemaker/badges/downloads.svg)](https://anaconda.org/bioconda/guidemaker)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/USDA-ARS-GBRU/GuideMaker?style=social)
[![Publish Docker images](https://github.com/USDA-ARS-GBRU/GuideMaker/actions/workflows/docker_ghcr_io.yml/badge.svg)](https://github.com/USDA-ARS-GBRU/GuideMaker/actions/workflows/docker_ghcr_io.yml)


CRISPR-Cas systems have expanded the possibilities for gene editing in bacteria and eukaryotes. There are many excellent tools for designing the CRISPR-Cas guide RNAs for model organisms with standard Cas enzymes. GuideMaker is intended as a fast and easy-to-use design tool for atypical projects with 1) non-standard Cas enzymes, 2) non-model organisms, or 3) projects that need to design a panel of guide RNAs (gRNA) for genome-wide screens.

GuideMaker can rapidly design gRNAs for gene targets across the genome from a degenerate protospacer adjacent motif (PAM) and a GenBank file or Fasta and GFF/GTF file. The tool applies Hierarchical Navigable Small World (HNSW) graphs to speed up the comparison of guide RNAs enabling the user to design gRNAs for all genes for a typical bacterial genome and PAM sequence in about 1-2 minutes on a laptop.

GuideMaker enables the rapid design of genome-wide CRISPR/Cas gene function studies in non-model organisms with any Cas enzyme. While GuideMaker is designed with prokaryotic genomes in mind, it can process smaller eukaryotic genomes as well. GuideMaker is available as command-line software and as a **[web application](https://guidemaker.app.scinet.usda.gov)** at **https://guidemaker.app.scinet.usda.gov** and in the **[CyCverse Discovery Environment](https://de.cyverse.org/apps/de/16686f2a-3ca9-11ec-ba43-008cfa5ae621)**.


## Methods to access GuideMaker

GuideMaker can be easily accessed via:
- Web Application
- CyVerse Discovery Environment
- Command Line
- Local Web Application

**NOTE:** *Our web application runs on a small server instance and is primarily designed for the lower-memory requirements bacterial genomes. We recommend that users run larger genomes on the **[CyCverse Discovery Environment](https://de.cyverse.org/apps/de/518589c0-994a-11ea-9ea3-008cfa5ae621)**  or run GuideMaker locally as a command-line or web browser-based application.

1.[Web Application](https://guidemaker.app.scinet.usda.gov)|  2.[CyCverse Discovery Environment](https://de.cyverse.org//apps/de/16686f2a-3ca9-11ec-ba43-008cfa5ae621)
:-------------------------:|:-------------------------:
[![Image of GuideMaker Web App](https://raw.githubusercontent.com/USDA-ARS-GBRU/GuideMaker/main/guidemaker/data/scinet.png)](https://guidemaker.app.scinet.usda.gov)|[![Image of GuideMaker Web App](https://raw.githubusercontent.com/USDA-ARS-GBRU/GuideMaker/main/guidemaker/data/cyverse.png)](https://de.cyverse.org//apps/de/16686f2a-3ca9-11ec-ba43-008cfa5ae621)


## 3.Command Line

GuideMaker requires **Python 3.11 or later** (the Docker image uses 3.12). It no longer needs `bedtools` or any other external program. The published Docker image and a standard `pip install` use the portable build of the nearest-neighbor search library (`nmslib`), which does not require AVX.

GuideMaker can be installed from:

### Docker image (preferred method)

The image is published to the GitHub Container Registry (https://github.com/orgs/USDA-ARS-GBRU/packages?repo_name=GuideMaker). It is built on a patched Ubuntu 24.04 base, runs as a non-root user and is scanned for known vulnerabilities on every pull request. It is built for `linux/amd64` and `linux/arm64`, and does not require AVX. Earlier releases were published as `guidemaker-avx` and `guidemaker-nonavx`. `guidemaker-nonavx` has been removed, and `guidemaker-avx` is still updated for now but will be removed in a later release, so please switch to `guidemaker`.

```bash
docker pull ghcr.io/usda-ars-gbru/guidemaker
```

See [Running the docker image](#running-the-docker-image) below for usage.

### Bioconda

The Bioconda package may lag behind the latest release. Check the version it installs with `guidemaker -V`.

```bash
# Create a conda environment and install GuideMaker via Bioconda.
conda create --channel conda-forge --channel bioconda --name gmenv guidemaker

# Activate the conda env
conda activate gmenv

# Test the installation
guidemaker -h
```

### [GitHub](https://github.com/USDA-ARS-GBRU/GuideMaker)

Install from source to get the latest code:

```bash
# Create a conda environment with a supported Python
conda create -n gmenv -c conda-forge pip python=3.12
conda activate gmenv

git clone https://github.com/USDA-ARS-GBRU/GuideMaker.git
cd GuideMaker
pip install .

# check if the installation works
guidemaker -h
```

The version is read from the git tags, so install from a git clone, not from a downloaded zip archive. For development and running the tests, also install the `dev` extra:

```bash
pip install ".[dev]"
pytest tests
```

### Dependencies

These are installed automatically by `pip install .` (see `pyproject.toml` for versions):

*   ``pyranges``
*   ``NMSLib``
*   ``Biopython``
*   ``NumPy`` (2.x) and ``Pandas``
*   ``onnxruntime`` (Doench on-target scores)
*   ``Streamlit`` (web app)
*   ``altair`` for plotting

``pyarrow`` and ``Pillow`` are also required with minimum versions that include security fixes.



### Command Line Usage

```
usage: guidemaker [-h] [--genbank GENBANK [GENBANK ...]] [--fasta FASTA [FASTA ...]] [--gff GFF [GFF ...]] --pamseq PAMSEQ --outdir OUTDIR [--raw_output_only]
                  [--pam_orientation {5prime,3prime}] [--guidelength [10-27]] [--lsr [0-27]] [--dtype {hamming,leven}] [--dist [0-5]] [--before [1-500]] [--into [1-500]]
                  [--knum [2-20]] [--controls [0-100000]] [--threads THREADS] [--log LOG] [--tempdir TEMPDIR] [--restriction_enzyme_list [RESTRICTION_ENZYME_LIST ...]]
                  [--attribute_key ATTRIBUTE_KEY] [--filter_by_attribute [FILTER_BY_ATTRIBUTE ...]] [--doench_efficiency_score] [--cfd_score] [--keeptemp] [--plot] [--config CONFIG]
                  [-V]

GuideMaker: Software to design gRNAs pools in non-model genomes and CRISPR-Cas systems

optional arguments:
  -h, --help            show this help message and exit
  --genbank GENBANK [GENBANK ...], -i GENBANK [GENBANK ...]
                        One or more genbank .gbk or gzipped .gbk files for a single genome. Provide this or GFF/GTF and fasta files
  --fasta FASTA [FASTA ...], -f FASTA [FASTA ...]
                        One or more fasta or gzipped fasta files for a single genome. If using a fasta, a GFF/GTF file must also be provided but not a genbank file.
  --gff GFF [GFF ...], -g GFF [GFF ...]
                        One or more GFF or GTF files (optionally gzipped) for a single genome. If using a GFF/GTF a fasta file must also be provided but not a genbank file.
  --pamseq PAMSEQ, -p PAMSEQ
                        A short PAM motif to search for, it may use IUPAC ambiguous alphabet
  --outdir OUTDIR, -o OUTDIR
                        The directory for data output
  --raw_output_only     if selected only the raw guide RNAs their positions will be returned the meet lsr and dist criteria
  --pam_orientation {5prime,3prime}, -r {5prime,3prime}
                        The PAM position relative to the target: 5prime: [PAM][target], 3prime: [target][PAM]. For example, SpCas9 is 3prime. Default: '3prime'.
  --guidelength [10-27], -l [10-27]
                        Length of the guide sequence. Default: 20.
  --lsr [0-27]          Length of a seed region near the PAM site required to be unique. Default: 10.
  --dtype {hamming,leven}
                        Select the distance type. Default: hamming.
  --dist [0-5]          Minimum edit distance from any other potential guide. Default: 2.
  --before [1-500]      keep guides this far in front of a feature. Default: 100.
  --into [1-500]        keep guides this far inside (past the start site)of a feature. Default: 200.
  --knum [2-20]         how many sequences similar to the guide to report. Default: 5.
  --controls [0-100000]
                        Number of random control RNAs to generate. Default: 1000.
  --threads THREADS     The number of cpu threads to use. Default: 2
  --log LOG             Log file
  --tempdir TEMPDIR     The temp file directory
  --restriction_enzyme_list [RESTRICTION_ENZYME_LIST ...]
                        List of sequence representing restriction enzymes. Default: None.
  --attribute_key ATTRIBUTE_KEY
                        the attribute key in column 9 of the GFF/GTF file to use for filtering. Default: ID
  --filter_by_attribute [FILTER_BY_ATTRIBUTE ...]
                        List of locus ids. Default: None.
  --doench_efficiency_score
                        On-target scoring from Doench et al. 2016 - only for NGG PAM and guidelength=25: Default: None.
  --cfd_score           CFD score for assessing off-target activity of gRNAs with NGG pam: Default: None.
  --keeptemp            Option to keep intermediate files be kept
  --plot                Option to create GuideMaker plots
  --config CONFIG       Path to YAML formatted configuration file, default is /Users/rivers/Documents/guidemaker/guidemaker/data/config_default.yaml
  -V, --version         show program's version number and exit

To run the web app locally, in your terminal run: 
----------------------------------------------------------------------- 
streamlit run /your/path/to/guidemaker/guidemaker/data/app.py
 -----------------------------------------------------------------------

```

### Examples

Use case: Make 20 nucleotide guide sequences for SpCas9 (NGG) in the bacterium
_Carsonela ruddii_. The length of the seed region near the PAM required to be
unique in each guide is 11 nucleotides.

```bash
    guidemaker \
    -i tests/test_data/Carsonella_ruddii.gbk \
    -p NGG \
    --pam_orientation 3prime \
    --guidelength 20 \
    --lsr 11 \
    -o OUTDIR \
    --doench_efficiency_score \
    --threads 2

```

## 4. Running Web App locally

To run the web app locally, first complete the command line installation described above. The script that runs the web app is shown at the bottom of the `guidemaker -h` output. If you need to upload larger genomes you can change the `server.maxUploadSize` parameter, which is in MB.

```bash

streamlit run /[path to your install]/guidemaker/app.py --server.maxUploadSize 500

```
The version of GuideMaker is shown at the bottom of the page.

![Image of GuideMaker Web App](https://raw.githubusercontent.com/USDA-ARS-GBRU/GuideMaker/main/guidemaker/data/scinet.png)

## Running the docker image

Command line usage: mount a local folder so the container can read your genome and write results (here the current directory, which must be writable), and pass the `guidemaker` command:

```bash
docker pull ghcr.io/usda-ars-gbru/guidemaker
docker run --rm ghcr.io/usda-ars-gbru/guidemaker guidemaker -h

# Example: run on a genome in the current directory, writing results to ./OUTDIR.
# --user makes the files belong to you instead of the container's user.
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/data -w /data \
    ghcr.io/usda-ars-gbru/guidemaker \
    guidemaker -i Carsonella_ruddii.gbk -p NGG -o OUTDIR
```

Web App usage:

```bash
docker run --rm -p 8501:8501 ghcr.io/usda-ars-gbru/guidemaker
```
Now if you open your browser you can access the app at `http://127.0.0.1:8501`.

To build the image yourself, from the repository root:

```bash
docker build -f docker-images/Dockerfile \
  --build-arg GUIDEMAKER_VERSION=$(git describe --tags | sed 's/^v//; s/-\([0-9]*\)-g/+\1.g/') \
  -t guidemaker:local .
docker run --rm -p 8501:8501 guidemaker:local
```
The `GUIDEMAKER_VERSION` argument sets the version shown in the app. Without it the image reports 0.0.0. On Apple Silicon add `--platform linux/amd64` to build and run the x86-64 image.



## Using GuideMaker's results

_This section provides information on how to use GuideMaker's results to create a molecular protocol for pooled CRISPR screens._

<h4
	style="color: #003087"
	>Pooled CRISPR Experiments
</h4>

Experiments that target the entire genome, or many genes at once, are typically performed in pooled experiments where 100-100,000+ targets are tested simultaneously. The pooled oligonucleotides for each gRNA are cloned in one batch and used simultaneously in the designed experiment. Each gRNA sequence acts as a barcode that can be quantified with high-throughput sequencing to elucidate each target's relative importance under the experimental conditions.


<h4 style="color: #003087" >Vectors for gRNA Cloning</h4>

Genome-scale CRISPR experiments require a gRNA vector amenable to high-throughput cloning, most often through [Golden Gate cloning](https://blog.addgene.org/plasmids-101-golden-gate-cloning), a restriction enzyme-dependent reaction. Plasmids to express gRNA are available from Addgene can be found at the link below, though not all of these are compatible with high-throughput cloning.


<h4 style="color: #003087" >Addgene: CRISPR Plasmids - Empty gRNA Vectors</h4>

After running GuideMaker, the designed gRNA output can be downloaded and with minor adjustments, the targets can be ordered as oligos for cloning. Pooled oligonucleotides can be purchased from several vendors, including those listed below. Pool sizes vary from 100 to over 200,000 oligonucleotides. Vendor specifications for the number of oligos, oligo length, and cost per bp vary widely. For bacterial genome-scale experiments, as of 2021, Genscript offers pool sizes of 12,472 and 91,766 with up to 79 bp per oligo for list prices of $1600 and $4,000, respectively.

Some example vendors are:

*   [GenScript](https://www.genscript.com/precise-synthetic-oligo-pools.html)
*   [Twist Bioscience](https://www.twistbioscience.com/products/oligopools)
*   [Agilent](https://www.agilent.com/en/product/sureprint-oligonucleotide-library-synthesis/oligonucleotide-library-synthesis/sureprint-oligonucleotide-libraries-288039)
*   [Arbor Biosciences](https://arborbiosci.com/oligos-and-arrays/dna-and-rna-oligo-pools/)

Most pools require amplification before cloning to convert the ssDNA to dsDNA and increase the concentration for efficient cloning. Accordingly, adding a constant region at the 3' end for primer binding is recommended. Sub-pools can also be amplified by adding unique constant regions to some oligos, enabling the large-scale synthesis to be split amongst organisms or specific targets in a single organism. Because Golden Gate cloning utilizes restriction enzymes, filtering gRNA designs with the cognate restriction enzyme recognition sites is necessary, a feature found in GuideMaker. A general protocol for cloning pooled gRNA from synthesized oligonucleotides from IDT is linked below, though similar workflows can be used for pools from other vendors.

*   [Cloning high-quality CRISPR libraries with oPool Oligo Pools (SYB-10182-PR12/2019)](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/user-submitted-method/cloning-high-quality-crispr-libraries-with-opools-oligo-pools-user-method.pdf?sfvrsn=3db31607_7)
*   [Addgene: Guide to Using Pooled Libraries](https://www.addgene.org/guides/pooled-libraries/)

<h4 style="color: #003087">Pooled CRISPR Data Analysis</h4>

After the experiment, the cells are collected and DNA is isolated. The target sequence is then amplified and adaptors for high-throughput sequencing added. Several data analysis pipelines have been developed to identify target sequences over-represented or under-represented in the pool. The manuscript by Wang et al. (2019) provides a protocol for using a high-quality tool with these capabilities.


> Wang, B., Wang, M., Zhang, W. et al. Integrative analysis of pooled CRISPR genetic screens using MAGeCKFlute. Nat Protoc 14, 756–780 (2019). https://doi.org/10.1038/s41596-018-0113-7



### Reporting Errors and Suggestions

Open the GuideMaker [github repo](https://github.com/USDA-ARS-GBRU/GuideMaker), navigate to the `Issues` page and submit an `issue` to report difficulties, errors, or suggestions for improvements. 

![Image of GuideMaker Web App](https://raw.githubusercontent.com/USDA-ARS-GBRU/GuideMaker/main/guidemaker/data/gitissue.png)


## GuideMaker Citation

Ravin Poudel, Lidimarie Trujillo Rodriguez, Christopher R Reisch, Adam R Rivers, GuideMaker: Software to design CRISPR-Cas guide RNA pools in non-model genomes, GigaScience, Volume 11, 2022, giac007, [DOI: 10.1093/gigascience/giac007](https://doi.org/10.1093/gigascience/giac007)

## API documentation

API documentation for the module can be found [here](https://usda-ars-gbru.github.io/GuideMaker/)

## License information

GuideMaker was created by the [United States Department of Agriculture - Agricultural Research Service
(USDA-ARS)](https://www.ars.usda.gov/). As a work of the United States Government, this software is available under
the [CC0 1.0 Universal Public Domain Dedication (CC0 1.0)](https://creativecommons.org/publicdomain/zero/1.0)




## About us

GuideMaker was developed by the USDA Agricultural Research Service, Genomics and Bioinformatics Research Unit group in Gainesville, FL led by Adam Rivers. Check out our other work at https://tinyecology.com.
