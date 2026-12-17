# ---- Build stage: Miniforge is only used to create /env and is not shipped ----
FROM condaforge/miniforge3:26.7.2-0 AS build

WORKDIR /app

# Compilers for packages with no prebuilt wheel (ncls and sorted_nearest on arm64).
# This stage is discarded, so they are not in the final image.
RUN apt-get update && apt-get install -y --no-install-recommends build-essential && \
    rm -rf /var/lib/apt/lists/*

# Copy only the environment definition first
COPY environment.yml /app/environment.yml

# Create a dedicated env (NOT base)
RUN mamba env create -p /env -f /app/environment.yml && \
    mamba clean --all -f -y

ENV PATH=/env/bin:$PATH

# Copy source code and install the package. .git is not in the build context, so
# setuptools-scm cannot read the version; the build passes it in, e.g.
#   --build-arg GUIDEMAKER_VERSION=$(git describe --tags | sed 's/^v//; s/-\([0-9]*\)-g/+\1.g/')
ARG GUIDEMAKER_VERSION=0.0.0
ENV SETUPTOOLS_SCM_PRETEND_VERSION=$GUIDEMAKER_VERSION
COPY . /app
RUN pip install --no-cache-dir --root-user-action=ignore .

# Fail the build if a vulnerable pyarrow/Pillow/Brotli ended up in the environment
RUN python /app/docker-images/check_deps.py

# ---- Runtime stage: patched Ubuntu plus /env and the app, no base conda ----
FROM ubuntu:24.04

RUN apt-get update && apt-get -y upgrade && apt-get clean && rm -rf /var/lib/apt/lists/* && \
    groupadd -g 10001 guidemaker && \
    useradd -u 10001 -g guidemaker -m -s /usr/sbin/nologin guidemaker

# The app writes result downloads inside Streamlit's static folder (in /env) and working
# files in /app, so both belong to the app user.
COPY --from=build --chown=guidemaker:guidemaker /env /env
COPY --from=build --chown=guidemaker:guidemaker /app /app

WORKDIR /app

ENV PATH=/env/bin:$PATH
ENV STREAMLIT_CONFIG_DIR=/home/guidemaker/.streamlit

EXPOSE 8501

HEALTHCHECK --interval=30s --timeout=10s --start-period=5s --retries=3 \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://localhost:8501/_stcore/health', timeout=10)" || exit 1

USER guidemaker

CMD ["streamlit", "run", "guidemaker/app.py", "--server.port=8501", "--server.address=0.0.0.0"]