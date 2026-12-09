FROM mcr.microsoft.com/devcontainers/python:1-3.12-bookworm

RUN apt-get update && export DEBIAN_FRONTEND=noninteractive \
    && apt-get install -y --no-install-recommends \
       build-essential cmake ninja-build gdb \
    && rm -rf /var/lib/apt/lists/*
