# Prepare vendor dependencies

Run the commands from the `benchmark/` directory containing the `Dockerfile`.
Use Git and curl to obtain the pinned sources. The commands below assume the
dependency paths are empty. If you already have a copy, check its version or
commit before reusing it.

## Download the sources

```sh
mkdir -p vendor/qtltools_1.3.1

curl -fL https://cran.r-project.org/src/contrib/Archive/bnlearn/bnlearn_4.9.tar.gz \
  -o vendor/bnlearn_4.9.tar.gz

git clone --no-checkout https://github.com/audreyfulab/mrpc.git vendor/MRPC
git -C vendor/MRPC -c core.autocrlf=false checkout --detach \
  c4968a4c67ced1c291d263244168f954a931c56e

git clone --no-checkout https://github.com/TreesLab/eLncRNA_mediation.git \
  vendor/eLncRNA_mediation
git -C vendor/eLncRNA_mediation -c core.autocrlf=false checkout --detach \
  507be82477080a2919467260f56500b0f50caf8b

qtltools_source=https://raw.githubusercontent.com/qtltools/qtltools/a9606ee736d8489e3ec54c8b8c92c32fecad3bd0
curl -fL "$qtltools_source/scripts/qtltools_runFDR_cis.R" \
  -o vendor/qtltools_1.3.1/qtltools_runFDR_cis.R
curl -fL "$qtltools_source/LICENSE" -o vendor/qtltools_1.3.1/LICENSE
```

The Docker build installs bnlearn 4.9 from the downloaded archive and MRPC 3.2.0
from the checked-out package directory. The analysis calls scripts from the
TreesLab checkout and uses the QTLtools 1.3.1 R script to compute cis-QTL FDR
thresholds. The Docker base image supplies the QTLtools executable.

## Check the files

```text
vendor/
├── bnlearn_4.9.tar.gz
├── MRPC/
│   └── DESCRIPTION
├── eLncRNA_mediation/
│   └── 04_get_trios/
│       └── scripts/
│           └── run_bnlearn.R
└── qtltools_1.3.1/
    ├── LICENSE
    └── qtltools_runFDR_cis.R
```

Check the two Git commit IDs against the values above and verify the downloads.
On Linux, `sha256sum -c` can be used in place of `shasum -a 256 -c`.

```sh
git -C vendor/MRPC rev-parse HEAD
git -C vendor/eLncRNA_mediation rev-parse HEAD

shasum -a 256 -c <<'EOF'
5159ab0e4b4785ce830726284bdd52d8e1e444a34109b657d022c07b14449227  vendor/bnlearn_4.9.tar.gz
345a566b33d2c3380ebb15a9b1cae7225339718ac028d2eb2d3ebffd56fcde02  vendor/qtltools_1.3.1/qtltools_runFDR_cis.R
EOF
```

The QTLtools checksum above applies to the upstream file with LF line endings.
The checksum in `source_manifest.json` applies to the CRLF copy in the
archived package. The two files match after line-ending normalization.

Once these dependencies are in place, follow the Docker build instructions in
the [analysis README](../../README.md).
