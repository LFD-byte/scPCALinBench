# containers

Recipes for container images of this project's environment:

- `Dockerfile`: builds an image whose software comes from `pixi.lock`
  (lesson 08), so the container and your laptop cannot drift apart.
- `apptainer.def`: the same for HPC clusters that use Apptainer.

## Published image

The `Container` workflow (`.github/workflows/container.yml`) builds the image
on GitHub's Linux machines when a release tag is pushed (or by hand from the
Actions page), reruns the whole analysis inside it, then pushes it to
`ghcr.io/lfd-byte/scpcalinbench:<version>` and attaches
`scpcalinbench_<version>.tar.gz` to the release. Its summary page records the
image digest.

| Version | Image digest |
|---|---|
| 1.0.0 | `sha256:bbdca660640f033424a18f77b0e986130ccaa60064d862300d82c1b66f2d679f` |

```bash
docker pull ghcr.io/lfd-byte/scpcalinbench:1.0.1
docker run --rm ghcr.io/lfd-byte/scpcalinbench:1.0.1 python --version
```

From the saved copy instead of the registry:

```bash
docker load < scpcalinbench_1.0.1.tar.gz
```

## Build it yourself

From the project folder:

```bash
docker build --platform linux/amd64 -f containers/Dockerfile \
  --build-arg ENV_NAME=default -t scpcalinbench:1.0.1 .
docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work scpcalinbench:1.0.1 \
  bash -c "python scripts/download_data.py && snakemake --cores 4 && quarto render reports/scpcalinbench-report.qmd"
```

The image is for `linux/amd64`; on an Apple-silicon Mac Docker runs it through
emulation, which is slower than `pixi run reproduce`.

## Apptainer

```bash
apptainer build containers/scpcalinbench.sif docker://ghcr.io/lfd-byte/scpcalinbench:1.0.1
apptainer exec --bind "$PWD":/work --pwd /work containers/scpcalinbench.sif python --version
```
