FROM condaforge/miniforge3:26.7.2-0

# 0. Patch the base image: Ubuntu packages and the base conda environment. This picks up fixed
#    Brotli (CVE-2026-111497) and nghttp2 (CVE-2023-44487) that postdate the base image build.
RUN apt-get update && apt-get -y upgrade && apt-get clean && rm -rf /var/lib/apt/lists/* && \
    mamba update -n base -y --all && mamba clean --all -f -y

# 1. Create non-root user and ensure their home directory is generated (-m instead of -M)
RUN groupadd -g 10001 guidemaker && \
    useradd -u 10001 -g guidemaker -m -s /sbin/nologin guidemaker

WORKDIR /app

# 2. Copy only environment definition first
COPY environment.yml /app/environment.yml

# 3. Create a dedicated env (NOT base)
RUN mamba env create -p /env -f /app/environment.yml && \
    mamba clean --all -f -y

# Ensure conda activates correctly
ENV PATH=/env/bin:$PATH

# Force Streamlit to use its newly permitted home directory for config storage
ENV STREAMLIT_CONFIG_DIR=/home/guidemaker/.streamlit

# 4. Copy source code
COPY . /app

# 5. Install your package via pip inside conda env
RUN pip install --no-cache-dir --root-user-action=ignore .

# 5b. Fail the build if a vulnerable pyarrow/Pillow/Brotli ended up in the environment
RUN python /app/docker-images/check_deps.py

# 6. Permissions (Added ownership of the generated home directory)
RUN chown -R guidemaker:guidemaker /app /env /home/guidemaker

EXPOSE 8501

# 7. Healthcheck (Swapped to 'python' to ensure it uses the activated 3.12 environment runner)
HEALTHCHECK --interval=30s --timeout=10s --start-period=5s --retries=3 \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://localhost:8501/_stcore/health', timeout=10)" || exit 1

USER guidemaker

# 8. Streamlit runner
CMD ["streamlit", "run", "guidemaker/app.py", "--server.port=8501", "--server.address=0.0.0.0"]
