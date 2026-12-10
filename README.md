## Dependencies


Most deps are installed via pixi.

See lockfile for version details.

Important stuff (infrastructural, for actually running the workflow) are as follows: 

- pixi v0.59.0 (deps below are managed via pixi)
- snakemake
- snakemake-executor-plugin-slurm (if running on slurm system)

Some other dependencies must be installed outside of pixi.

- apptainer/singularity


## pixi setup

```
# first time developing the project
pixi init
pixi project channel add conda-forge
pixi project channel add bioconda
pixi config set --local run-post-link-scripts insecure
pixi add <pkgs>

# subsequent use
pixi install
pixi shell
```


## run

```
pixi shell

snakemake --use-apptainer --executor slurm --default-resources slurm_partition=main --jobs 100 --latency-wait 12 -kpn
```
