"""guidemaker/app.py A configuration template fo a streamlit web application version of Guidemaker."""

import os
import subprocess
import base64
import pathlib
from pathlib import Path
import uuid
from uuid import uuid4
from contextlib import contextmanager
import shutil

import pandas as pd
import altair as alt
from PIL import Image
import streamlit as st
from streamlit_tags import st_tags_sidebar
from copy import deepcopy

import guidemaker

apptitle = 'GuideMaker'
st.set_page_config(page_title=apptitle, page_icon=":eyeglasses:")

st.sidebar.markdown("## Select Parameters to Design gRNAs")


from pathlib import Path

# Resolves directly to: guidemaker/data/
DATA_DIR = Path(__file__).resolve().parent / "data"


# @contextmanager
# def genome_connect(db_bytes):
#     """Write input genome to local disk and clean after using."""
#     fp = Path(str(uuid4()))
#     with open("input.gbk", 'wb') as fp:
#         for i in db_bytes:
#             if guidemaker.is_gzip(i):
#                 with zip.open(i, 'rt') as f:
#                     fp = bytearray(f)
#                     file.write(fp)
#             else:
#                 with open(i, 'r') as f:
#                     fp = bytearray(f)
#                     file.write(fp)
#     conn = str(fp)
#     try:
#         yield conn
#     finally:
#         pass


@contextmanager
def genome_connect(db_bytes, filename):
    """Write input genome to local disk and clean after using."""
    filepath = Path(filename)
    with open(filepath, 'wb') as file:
        if isinstance(db_bytes, (bytes, bytearray)):
            file.write(db_bytes)
        elif hasattr(db_bytes, 'read'):
            file.write(db_bytes.read())
        elif isinstance(db_bytes, list):
            for i in db_bytes:
                if isinstance(i, (bytes, bytearray)):
                    file.write(i)
                elif hasattr(i, 'read'):
                    file.write(i.read())
                else:
                    file.write(bytearray(i))
    try:
        yield str(filepath)
    finally:
        if filepath.exists():
            try:
                os.remove(filepath)
            except OSError:
                pass

@contextmanager
def fasta_connect(db_bytes, filename):
    """Write input genome to local disk and clean after using."""
    filepath = Path(filename)
    with open(filepath, 'wb') as file:
        if isinstance(db_bytes, (bytes, bytearray)):
            file.write(db_bytes)
        elif hasattr(db_bytes, 'read'):
            file.write(db_bytes.read())
        elif isinstance(db_bytes, list):
            for i in db_bytes:
                if isinstance(i, (bytes, bytearray)):
                    file.write(i)
                elif hasattr(i, 'read'):
                    file.write(i.read())
                else:
                    file.write(bytearray(i))
    try:
        yield str(filepath)
    finally:
        if filepath.exists():
            try:
                os.remove(filepath)
            except OSError:
                pass

@contextmanager
def gff_connect(db_bytes, filename):
    """Write input genome to local disk and clean after using."""
    filepath = Path(filename)
    with open(filepath, 'wb') as file:
        if isinstance(db_bytes, (bytes, bytearray)):
            file.write(db_bytes)
        elif hasattr(db_bytes, 'read'):
            file.write(db_bytes.read())
        elif isinstance(db_bytes, list):
            for i in db_bytes:
                if isinstance(i, (bytes, bytearray)):
                    file.write(i)
                elif hasattr(i, 'read'):
                    file.write(i.read())
                else:
                    file.write(bytearray(i))
    try:
        yield str(filepath)
    finally:
        if filepath.exists():
            try:
                os.remove(filepath)
            except OSError:
                pass

@st.cache_data()
def run_command(args):
    """Run command, transfer stdout/stderr back into Streamlit and manage error."""
    st.info(f"Running:: '{' '.join(args)}'")
    result = subprocess.run(args, capture_output=True, text=True)
    try:
        result.check_returncode()
    except subprocess.CalledProcessError as e:
        st.error("An error occurred while executing GuideMaker. Please check your inputs and logs.")
        raise e


def get_binary_file_downloader_html(bin_file, file_label='File'):
    """Binary file downloader in html format."""
    with open(bin_file, 'rb') as f:
        data = f.read()
    bin_str = base64.b64encode(data).decode()
    href = f'<a href="data:application/octet-stream;base64,{bin_str}" download="{os.path.basename(bin_file)}">{file_label}</a>'
    return href


def read_markdown_file(markdown_file):
    """Read markdown file."""
    return Path(markdown_file).read_text()


def guidemakerplot(df):
    """Returns guidemaker plot describing PAM targets."""
    source = df
    brush = alt.selection_interval( encodings=['x'])
    binnum = int(round(source['Feature end'].max() / 200, 0))
    display_info = source.columns.tolist()

    # Feature density
    densityF = alt.Chart(source).transform_density(
    'Feature start',
    as_=['Feature start', 'Feature Density'],
    extent=[1, source['Feature end'].max()],
    bandwidth=binnum,
    ).mark_area(color='black', opacity=0.6).encode(
    x=alt.X('Feature start', axis=alt.Axis(title='Genome Coordinates (bp)', tickCount=5)),
    y='Feature Density:Q',
    ).properties(height=50)

    # gRNA density
    densityg = alt.Chart(source).transform_density(
    'Guide start',
    as_=['Guide start', 'Guide Density'],
    extent=[1, source['Feature end'].max()],
    bandwidth=binnum,
    ).mark_area(color='pink', opacity=0.6).encode(
    x=alt.X('Guide start', axis=alt.Axis(title='Genome Coordinates (bp)', tickCount=5)),
    y='Guide Density:Q',
    ).properties(height=50).add_params(brush)

    # locus tag
    locus = alt.Chart(source).mark_bar(cornerRadiusTopLeft=3, cornerRadiusTopRight=3).encode(
    x='count(locus_tag):Q',
    y=alt.Y('locus_tag', axis=alt.Axis(title='Locus')),
    color='PAM:N',
    tooltip=display_info
    ).transform_filter(
    brush
    ).interactive().properties(height=500)

    gmplot = densityF & densityg & locus
    return gmplot




def main(arglist: list = None):
    """Run web App."""
    header = "GuideMaker"
    subheader = "Software to design CRISPR-Cas guide RNA pools in non-model genomes 🦠 🧬"
    st.markdown(f'<strong style="font-family:Hoefler Text;font-size: 36px;color: #0021A5">{header}</strong>',
                unsafe_allow_html=True)
    st.markdown(
        f'<strong style="font-family:Hoefler Text;font-size: 18px;color: #FA4616">{subheader}</strong>', unsafe_allow_html=True)

    st.markdown("---")

    sessionID = str(uuid.uuid1())
    # st.write(sessionID)
    logfilename = sessionID + "_log.txt"

    # Create a downloads directory within the streamlit static asset directory
    # and write output files to it. Binary downloader as html file  has limited
    # file size for conversion. So, we need to write it to local folder.
    STREAMLIT_STATIC_PATH = pathlib.Path(st.__path__[0]) / 'static'
    DOWNLOADS_PATH = (STREAMLIT_STATIC_PATH / "downloads")
    if not DOWNLOADS_PATH.is_dir():
        DOWNLOADS_PATH.mkdir()

    # Define input parameters and widgets

    multiple_files_gbk = st.sidebar.file_uploader("Upload one or more Genome file [ .gbk, .gbk.gz]", type=[".gbk", ".gz",".gbff"], accept_multiple_files=True)
    genome = list( map(lambda x: x.getvalue(), multiple_files_gbk))

    multiple_files_fasta = st.sidebar.file_uploader("Upload one or more fasta file [ .fasta, .fasta.gz]", type=[".fasta", ".gz",".fna"], accept_multiple_files=True)
    fasta = list( map(lambda x: x.getvalue(), multiple_files_fasta))


    multiple_files_gff= st.sidebar.file_uploader("Upload gff/gtf file if you are using fasta [ .gff, .gtf]", type=[".gff", ".gtf"], accept_multiple_files=True)
    gff = list( map(lambda x: x.getvalue(), multiple_files_gff))

    DemoGenome = st.sidebar.selectbox("OR Use Demo GBK",['Carsonella_ruddii.gbk.gz','Pseudomonas_aeruginosa.gbk.gz'])
    DemoGenomepath = os.path.join(DATA_DIR,DemoGenome)
    demo = open(DemoGenomepath,"rb")
    #st.write("You selected this option ",xx)

  

    pam = st.sidebar.text_input("Input PAM Motif [ E.g. NGG ] ", "NGG")
    restriction_enzyme_list = st_tags_sidebar(label = 'Restriction Enzymes[e.g. NGRT]:',
                                                                  text  = 'Enter to add more', 
                                                                  value = ['NGRT'])
    #restriction_enzyme_list= st.sidebar.text_input("Restriction Enzymes list [ E.g. NGRT ] ", "NGRT")
    pam_orientation = st.sidebar.selectbox(
        "PAM Orientation [ Options: 3prime, 5prime ]", ("3prime", "5prime"))
    guidelength = st.sidebar.number_input('Guidelength [ Options: 10 - 27 ]', 10, 27, value=20)
    lsr = st.sidebar.number_input('Length of seed region[ Options: 0 - 27 ]', 0, 27, value=10)
    #dtype = st.sidebar.selectbox(
    #  "Type of Edit Distance [ Options: hamming, leven ]", ("hamming", "leven"))
    dist = st.sidebar.number_input('Edit Distance [Options: 0 - 5 ]', 0, 5, value=2)
    before = st.sidebar.number_input('Before [Options: 1 - 500 ]', 1, 500, value=100, step=50)
    into = st.sidebar.number_input('Into [Options: 1 - 500 ]', 1, 500, value=200, step=50)
    knum = st.sidebar.number_input('Similar Guides[Options: 2 - 20 ]', 2, 20, value=3)
    controls = st.sidebar.number_input('Control RNAs', 1, 1000, value=10, step=100)
    #threads = st.sidebar.number_input('Threads [ Options: 2, 4, 6, 8]', 2, 8, step=2)
                                                                  

    # Validate restriction enzyme tags to prevent CLI option injection (F-01)
    clean_enzyme_list = []
    for tag in restriction_enzyme_list:
        tag_str = str(tag).strip()
        if tag_str.startswith('-') or any(c not in 'ACGTMRWSYKVHDBXNacgtmrwsykvhdbxn' for c in tag_str):
            st.error(f"Invalid restriction enzyme tag '{tag_str}'. Tags cannot start with '-' or contain non-IUPAC DNA characters.")
            return
        clean_enzyme_list.append(tag_str.upper())

    gbk_filename = f"input_{sessionID}.gbk"
    fasta_filename = f"input_{sessionID}.fasta"
    gff_filename = f"input_{sessionID}.gff"

    scriptorun = None
    input_context = None

    if genome:
        input_context = genome_connect(genome, gbk_filename)
        input_args = ["-i", gbk_filename]
    elif fasta and gff:
        @contextmanager
        def combined_fasta_gff():
            with fasta_connect(fasta, fasta_filename) as f_conn:
                with gff_connect(gff, gff_filename) as g_conn:
                    yield (f_conn, g_conn)
        input_context = combined_fasta_gff()
        input_args = ["-f", fasta_filename, "-g", gff_filename]
    elif demo:
        input_context = genome_connect(demo, gbk_filename)
        input_args = ["-i", gbk_filename]

    if input_context is not None:
        args = ["guidemaker"] + input_args + [
            "-p", pam,
            "--guidelength", str(guidelength),
            "--pam_orientation", pam_orientation,
            "--lsr", str(lsr),
            "--dtype", "hamming",
            "--dist", str(dist),
            "--outdir", sessionID,
            "--log", logfilename,
            "--into", str(into),
            "--before", str(before),
            "--knum", str(knum),
            "--controls", str(controls),
            "--threads", "2",
            "--cfd_score",
            "--doench_efficiency_score",
            "--restriction_enzyme_list"
        ] + clean_enzyme_list
        scriptorun = args

    if st.sidebar.button("SUBMIT"):
        if scriptorun and input_context:
            with input_context:
                run_command(scriptorun)

    if os.path.exists(sessionID):
        source = pd.read_csv(os.path.join("./", sessionID, 'targets.csv.gz'), low_memory=False)

        accession_list = list(set(source['Accession']))
        for accession in accession_list:
            accession_df = source[source["Accession"] == accession]
            accession_info = f"**Accession:** {accession}"
            st.markdown(accession_info)
            st.write(guidemakerplot(accession_df))

        # F-02: Isolated downloads path per session
        session_downloads_path = DOWNLOADS_PATH / sessionID
        session_downloads_path.mkdir(parents=True, exist_ok=True)

        targets_out_path = session_downloads_path / "targets.csv.gz"
        controls_out_path = session_downloads_path / "controls.csv.gz"

        # Targets
        target_tab = f"✅ [Target Data](downloads/{sessionID}/targets.csv.gz)"
        targets = pd.read_csv(os.path.join("./", sessionID, 'targets.csv.gz'), low_memory=False)
        targets.to_csv(str(targets_out_path), index=False)

        # Controls
        control_tab = f"✅ [Control Data](downloads/{sessionID}/controls.csv.gz)"
        controls = pd.read_csv(os.path.join("./", sessionID, 'controls.csv.gz'), low_memory=False)
        controls.to_csv(str(controls_out_path), index=False)

        # logs
        with st.expander("Results"):
            st.write(target_tab)
            st.write(control_tab)
            if os.path.exists(logfilename):
                st.write(get_binary_file_downloader_html(
                    logfilename, '✅ Log File'), unsafe_allow_html=True)

    # Parameters Dictionary
    image = Image.open(guidemaker.APP_PARAMETER_IMG)
    optionals = st.expander("Parameter Dictionary", False)
    optionals.image(image, caption='GuideMaker Parameters', width='stretch')

    with st.expander("Designing Experiments with GuideMaker Results"):
        intro_markdown = read_markdown_file(guidemaker.APP_EXPERIMENT_FILE)
        st.markdown(intro_markdown, unsafe_allow_html=True)

    st.markdown("""
    ##### API documentation 📖

    API documentation for the module can be found [here](https://github.com/USDA-ARS-GBRU/GuideMaker)


    ##### License information ©️

    *Guidemaker was created by the United States Department of Agriculture - Agricultural Research Service (USDA-ARS). As a work of the United States Government this software is available under the CC0 1.0 Universal Public Domain Dedication (CC0 1.0)*

    """)

    st.markdown("""
     ##### Citation information

     Ravin Poudel, Lidimarie Trujillo Rodriguez, Christopher R Reisch, Adam R. Rivers, GuideMaker: Software to design CRISPR-Cas guide RNA pools in non-model genomes, GigaScience, Volume 11, 2022, giac007, https://doi.org/10.1093/gigascience/giac007

    """)

    st.markdown("---")
    st.caption(f"GuideMaker version {guidemaker.__version__}")

    # Cleanup session-specific files
    try:
        shutil.rmtree(sessionID, ignore_errors=True)
        if os.path.exists(logfilename):
            os.remove(logfilename)
        for fn in [gbk_filename, fasta_filename, gff_filename]:
            if os.path.exists(fn):
                os.remove(fn)
    except Exception:
        pass

if __name__ == "__main__":
    main()