# Oracle VPS tool environment

The run used **Ubuntu 22.04 on aarch64**. The system Python and command-line utilities were available alongside a user-space micromamba environment named `c15`. [env_tools.sh](../launchers/env_tools.sh) prepends `$HOME/micromamba/envs/c15/bin` to the existing PATH. Each launcher sources it from `~/c15_rerun/meta/env_tools.sh`.

| Command or library | Recorded version |
|---|---|
| fastp | 0.23.4 |
| BWA | 0.7.17-r1188 |
| SAMtools | 1.19.2 |
| BCFtools | 1.19 |
| HTSlib used by SAMtools and BCFtools | 1.19.1 |
| Python | 3.10.12 |

## Reconstructing a comparable environment

These are installation instructions for a **new** Ubuntu 22.04 ARM64 machine. They are based on the observed versions and PATH. The archive has no original micromamba package lock or complete build list. Treat the commands as a reconstruction recipe. Confirm the resolved versions locally before starting work.

1. Install the system utilities, including the external GNU time executable at `/usr/bin/time`. The Ubuntu ARM64 BWA package supplies the 0.7.17 series. The shell built-in `time` does not replace the external binary.

```bash
sudo apt-get update
sudo apt-get install -y bash coreutils findutils util-linux gawk gzip tar bzip2 diffutils procps time python3 bwa
test -x /usr/bin/time
```

2. Install [micromamba for Linux aarch64](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) and make the `micromamba` command available. Create a new named environment under the prefix expected by the launchers. The remaining tools resolve from the system PATH. Keep the bioinformatics tool pins when checking solver output.

```bash
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
micromamba create -n c15 --override-channels -c conda-forge -c bioconda \
  fastp=0.23.4 samtools=1.19.2 bcftools=1.19 htslib=1.19.1
```

3. In a shell at the repository root, check the **resolved** executables. Compare both HTSlib version lines and the BWA revision with the table. For a fresh run, keep an environment export and these version reports with that run. A different operating system, package build or executable path may invalidate an existing run manifest.

```bash
source launchers/env_tools.sh
uname -m
for tool in fastp bwa samtools bcftools python3 gzip sha256sum flock df awk stat find tee sort cmp du free
do
  command -v "$tool" || exit 1
done
/usr/bin/time --version
fastp --version
bwa 2>&1 | head -n 4
samtools --version | head -n 2
bcftools --version | head -n 2
python3 --version
sort --version | head -n 1
micromamba list -n c15
```

The original guide also discusses other Ubuntu and Python versions. The table above records the December 16 call. The C++ compiler used by the previous A9 branch and the PowerShell/.NET and numerical Python dependencies for [local analysis](../analysis/) are separate from this upstream environment.
