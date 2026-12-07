#!/bin/bash

# Build and push Docker image for PIPseq QC Pipeline to ECR
# Usage: ./build_and_push.sh [tag]
#   tag: Optional tag for the image (default: latest)

set -e

# Configuration
AWS_REGION="${AWS_REGION:-us-east-1}"
ECR_REGISTRY="${ECR_REGISTRY:-}"  # Set this to your ECR registry URL (e.g., 123456789012.dkr.ecr.us-east-1.amazonaws.com)
REPOSITORY_NAME="pipseq-qc"
IMAGE_TAG="${1:-latest}"

# Check if ECR_REGISTRY is set
if [ -z "$ECR_REGISTRY" ]; then
    echo "ERROR: ECR_REGISTRY environment variable is not set"
    echo "Set it to your ECR registry URL, e.g.:"
    echo "  export ECR_REGISTRY=123456789012.dkr.ecr.us-east-1.amazonaws.com"
    exit 1
fi

# Full image name
IMAGE_NAME="${ECR_REGISTRY}/${REPOSITORY_NAME}:${IMAGE_TAG}"

echo "Building Docker image: ${IMAGE_NAME}"
echo "Region: ${AWS_REGION}"
echo ""

# Navigate to docker directory
cd "$(dirname "$0")"

# The pre-flight barcode lists aren't in git (see qc/barcode_lists/README.md); check them before
# doing anything else. (The Dockerfile checks the md5s again inside the build.)
for entry in cb16bd781b8b3759995099b0c3951d21:pipseq_barcode_sequence.txt \
             dd93afa3bdb27724540c0b6900a6beb2:whitelist_ealr_crispr_20241217.txt; do
    want="${entry%%:*}"; f="qc/barcode_lists/${entry#*:}"
    if [ ! -f "$f" ]; then
        echo "ERROR: $f is missing -- see qc/barcode_lists/README.md"
        exit 1
    fi
    got=$( (md5sum "$f" 2>/dev/null || md5 -r "$f") | cut -d' ' -f1)
    if [ "$got" != "$want" ]; then
        echo "ERROR: $f has md5 $got, expected $want -- see qc/barcode_lists/README.md"
        exit 1
    fi
done

# Authenticate Docker to ECR
echo "Authenticating to ECR..."
aws ecr get-login-password --region ${AWS_REGION} | docker login --username AWS --password-stdin ${ECR_REGISTRY}

# Create ECR repository if it doesn't exist
echo "Ensuring ECR repository exists..."
aws ecr describe-repositories --repository-names ${REPOSITORY_NAME} --region ${AWS_REGION} 2>/dev/null || \
    aws ecr create-repository --repository-name ${REPOSITORY_NAME} --region ${AWS_REGION}

# Build the Docker image. Build context is qc/: the Dockerfile COPYs requirements.txt and
# barcode_lists/ from there.
echo "Building Docker image from qc/Dockerfile..."
docker build -t ${IMAGE_NAME} -f qc/Dockerfile qc/

# Push to ECR
echo "Pushing image to ECR..."
docker push ${IMAGE_NAME}

echo ""
echo "✓ Successfully built and pushed: ${IMAGE_NAME}"
echo ""
echo "To use this image, pass it as --qc_container, e.g.:"
echo "  nextflow run main.nf --qc_container '${IMAGE_NAME}' ..."
