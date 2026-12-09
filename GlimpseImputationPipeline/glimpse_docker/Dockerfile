FROM temp_glimpse_base

# The GLIMPSE2 base image (multi-stage build since GLIMPSE v2.1.0) is a slim runtime image
# that already ships bcftools, bgzip and tabix, but no build tools or wget.

# Install required packages
RUN apt-get update && \
    DEBIAN_FRONTEND="noninteractive" apt-get install -y --no-install-recommends openjdk-8-jre-headless curl ca-certificates python3 && \
    rm -rf /var/lib/apt/lists/*

# The base image installs the GLIMPSE2 tools to /usr/local/bin, but the WDL tasks call them as /bin/GLIMPSE2_*
RUN ln -s /usr/local/bin/GLIMPSE2_* /bin/

# Download picard (for updating sequence dictionary)
RUN curl -fsSL -o /picard.jar https://github.com/broadinstitute/picard/releases/download/2.26.11/picard.jar

WORKDIR /
# Install gcloud
RUN curl -O https://dl.google.com/dl/cloudsdk/channels/rapid/downloads/google-cloud-cli-linux-x86_64.tar.gz && \
tar -xzf google-cloud-cli-linux-x86_64.tar.gz && \
./google-cloud-sdk/install.sh -q --path-update True && \
rm google-cloud-cli-linux-x86_64.tar.gz

# Fail the build if any tool used by the WDL tasks is missing, at the paths the WDLs use
RUN for tool in chunk split_reference phase ligate; do /bin/GLIMPSE2_$tool --help > /dev/null || exit 1; done && \
    bcftools --version > /dev/null && \
    tabix --version > /dev/null && \
    java -version && \
    test -s /picard.jar && \
    /google-cloud-sdk/bin/gcloud --version > /dev/null
