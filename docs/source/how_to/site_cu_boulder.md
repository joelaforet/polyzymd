(cu-boulder-site-notes)=
# Site notes: CU Boulder

Use these notes when you run PolyzyMD on the CU Boulder Research Computing
clusters, Alpine and Blanca. On another cluster, see {doc}`hpc_slurm` and
{doc}`hardware_platforms`.

:::{admonition} Pixi environments
:class: tip

The commands below use `pixi run -e build` for simulations and
`pixi run -e analysis` for analyses. You can also activate an environment
once with `pixi shell -e build`.
:::

## Choose the cluster

CU Boulder runs two SLURM clusters. Alpine is the shared campus cluster.
Blanca has condo nodes that research groups own. Load the module of the
cluster before you submit:

```bash
ml slurm/alpine   # shared campus cluster
ml slurm/blanca   # condo nodes owned by research groups
```

:::{important}
Run `ml slurm/blanca` before `sbatch`, `polyzymd submit`, or
`polyzymd analyze --submit` to use Blanca. A GROMACS `module_load` runs only
in the job, so it cannot load the scheduler module for `submit`. If you do not, SLURM does not show
the Blanca partitions. `polyzymd status` and `polyzymd cancel` also need the
module of the cluster that runs the jobs.
:::

## Give a partition, an account, and a QoS

Both clusters refuse a job without all three. The presets of
`polyzymd submit` (see {doc}`hpc_slurm`) and of `polyzymd analyze --submit`
(see {doc}`hpc_execution`) set them. In a batch script that you write
yourself, use these values:

| Flag | Alpine | Blanca |
|------|--------|--------|
| `--partition` | `acpu` (CPU); `aa100`, `al40`, or `ami100` (GPU); `acompile` (installs and builds) | `blanca-<group>`, for example `blanca-shirts` |
| `--account` | Your allocation; `ucb-general` is open to every CU Boulder user | The same as the partition |
| `--qos` | `cpu-normal` (CPU), `gpu-normal` (GPU), `compile` (`acompile`) | The same as the partition, or `preemptable` |

These are the Alpine values of October 2026. CURC renames partitions and QoS
values from time to time; if `sbatch` refuses one, list what you may use with
the `sacctmgr` command below and check a job with `sbatch --test-only`. A job
that stays pending with the reason `AssocMaxJobsLimit` was given an account
that cannot run jobs. Use another account.

Alpine GPU partitions are often full. `sbatch --test-only` with your flags
and `--wrap true` prints an estimated start time without submitting; `al40`
is an alternative when `aa100` is busy. For a short GPU test, Alpine has a
test reservation with A100 slices: QoS `gpu-testing`, GPU type
`a100_3g.20gb`, and `--reservation=a100_test` (the `testing` preset sets them).

The simulation presets `blanca-shirts` and `blanca-chbe-rdi` use the
`preemptable` QoS. The owner's jobs can then preempt a job at any moment.
CURC documents a grace period of up to 120 s, with `SIGTERM` sent first (see
[Blanca: other considerations](https://curc.readthedocs.io/en/latest/clusters/blanca/blanca.html#other-considerations)).
In October 2026, `sacctmgr` showed `GraceTime=00:00:00` for the `preemptable`
QoS and `GraceTime=120` for the Blanca partitions, and two preempted PolyzyMD
jobs didn't show any sign of a `SIGTERM`. PolyzyMD doesn't depend on the grace
period because SLURM puts a preempted job back in the queue (the job script allows
requeueing), and the requeued job continues from the replicate's newest
restart state, saved every minute.

For example, on Blanca:

```bash
#SBATCH --partition=blanca-shirts
#SBATCH --account=blanca-shirts
#SBATCH --qos=blanca-shirts
```

If you omit `--partition` on Blanca, `sbatch` fails with
*"A partition has not been provided"*. The message refers to Alpine
documentation. Add `--partition=blanca-<group>` and submit again.

To list the accounts, partitions, and QoS values that you can use:

```bash
sacctmgr show association user=$USER format=account,partition,qos
```

(cu-boulder-build)=
## Build the systems on a compute node

`polyzymd submit` does not build. Build each replicate first, in a compute
job, not on a login node. On Alpine, use the `acompile` partition, which
usually starts at once; install the environments there too:

```bash
ml slurm/alpine
sbatch --partition=acompile --qos=compile --account=ucb-general \
    --ntasks=1 --cpus-per-task=4 --time=01:00:00 \
    --wrap "pixi run -e build polyzymd build -c config.yaml -r 1-3"
```

In October 2026 this built Trp-cage in water (6,138 atoms) in 4 minutes, and
a `pixi install -e build` in the same kind of job took 9 minutes. On Blanca,
this command builds three replicates on a CPU node of the condo:

```bash
ml slurm/blanca
srun --partition=blanca,blanca-shirts --account=blanca-shirts --qos=preemptable \
    --ntasks=1 --cpus-per-task=8 --mem=32G --time=01:00:00 \
    pixi run -e build polyzymd build -c config.yaml -r 1-3
```

The quickstart system took 3 minutes. A preempted `srun` stops with an error;
run it again. For a config with `engine: gromacs`, the same command writes the
GROMACS inputs. To submit an OpenMM config with `--engine gromacs`, add
`--format gromacs` to the build.

## Submit simulations

`submit` checks that each replicate has a complete build. If a replicate doesn't
have one, it stops before writing any job script and prints the `polyzymd build`
command to run.

The Alpine presets (`aa100`, `al40`, and `testing`) set a lab allocation as the
account. Pass your own allocation with `--account`:

```bash
ml slurm/alpine
pixi run -e build polyzymd submit \
    -c config.yaml \
    --preset aa100 \
    --account <account> \
    --replicates 1-5
```

Try a new system with a short job first. The `testing` preset asks for an
A100 slice in Alpine's test reservation: partition `aa100`, QoS
`gpu-testing`, GPU type `a100_3g.20gb`, `--reservation=a100_test`, and a 5:59
time limit:

```bash
ml slurm/alpine
pixi run -e build polyzymd submit \
    -c config.yaml \
    --preset testing \
    --account <account> \
    --pixi-env auto \
    --replicates 1
```

On Alpine, keep the trajectories in scratch and the scripts and logs in
project storage:

```bash
pixi run -e build polyzymd submit \
    -c config.yaml \
    --preset aa100 \
    --account <account> \
    --projects-dir /projects/$USER/polyzymd \
    --scratch-dir /scratch/alpine/$USER/polyzymd_sims \
    --replicates 1-5
```

On Blanca, the preset sets the partition, the account, and the QoS. This
OpenMM submission ran on Blanca on 7 October 2026:

```bash
ml slurm/blanca
pixi run -e build polyzymd submit \
    -c config.yaml \
    --preset blanca-shirts \
    --pixi-env auto \
    --replicates 1-3
```

For OpenMM, `--pixi-env auto` selects `sim-cuda-12-4` on Blanca. This
environment doesn't include OpenFF, so the job loads the build and can't make one.

### Blanca GPU features

`--constraint` takes the feature names of the Blanca GPU nodes: `A40`,
`A100`, `L40`, `h100` (lower case), `V100`, and `rtx6000`. `L40` also selects
some nodes whose GPUs are L40S. There is no `L40S` feature. An L40S node
without the `L40` feature cannot be selected by name, and
`--constraint L40S` fails with *"Invalid feature specification"*. For
example, `--constraint "A40|A100|L40"`. `sinfo -N -o "%N %f %G"` lists each
node's features and GPUs.

(excluded-blanca-gpu-nodes)=
## Excluded Blanca GPU nodes

The `blanca-shirts` and `blanca-chbe-rdi` presets give SLURM an `--exclude`
list. Jobs do not start on these nodes:

| Node | Reason |
|------|--------|
| `bgpu-bortz1` | Unreliable node |
| `bgpu-g4-u20` | NVIDIA driver 525.147. The pinned `sim-cuda-12-4` builds need driver 550 or newer. |
| `bgpu-g4-u24` | The same old driver as `bgpu-g4-u20` |

Without the list, a job on `bgpu-g4-u20` or `bgpu-g4-u24` logs
`ROUTING: sim-cuda-12-4 is incompatible with driver 525.147`. It then uses one
of its three routing attempts and submits again. A chain that gets both nodes
in a row uses all its attempts and stops with
`FATAL: CUDA routing failed after 3 retries`.

A running chain keeps the exclude list of its current script until its next
submission.

To use a different list, pass `--exclude`. For example, test a node again after
CURC upgrades its driver:

```bash
pixi run -e build polyzymd submit \
    -c config.yaml \
    --preset blanca-shirts \
    --exclude bgpu-bortz1 \
    --replicates 1
```

`--exclude` replaces the preset's list. It does not add to it. Pass
`--exclude ""` to avoid excluding any nodes. Leave out the option to keep the
preset's list.

## Run GROMACS

### Tested Blanca nodes

A GROMACS acceptance test ran on 14 August 2026 with the `blanca-shirts`
account and QoS. Both short jobs used GROMACS 2024.2 from the site module.

| Mode | Node | Hardware | Result |
|------|------|----------|--------|
| CPU | `bgpu-shirts3` | 2 CPU threads | 20-step test completed |
| GPU | `bgpu-shirts1` | NVIDIA A40, driver 550.90.07 | 20-step GPU nonbonded test completed |

The site module reported CUDA GPU support. These results apply only to the
tested module and nodes. Run the short test again after a module or driver
update.

On 7 October 2026, the quickstart GROMACS config ran minimization,
equilibration, and production on a Blanca GPU through `polyzymd submit`. That
test gave `gmx_binary` a wrapper script that loads the module.

On the Blanca compute nodes, `gromacs/2024.2` provides `gmx`, a thread-MPI
build with CUDA, and `gmx_mpi`. The login node cannot load this module. The
job loads it instead. `polyzymd submit` starts the job with `sbatch --export=NONE`,
and the job script runs `module_load`.

### Recipes

Each recipe gives the `gromacs:` block of `config.yaml` and the submit
command. Build the replicates first (see {ref}`cu-boulder-build`).
Blanca has mixed GPU types, so pass `--constraint` for GPU jobs. See
{doc}`run_gromacs` for the reason.

**Blanca, 1 GPU, site module.** The equivalent of the 7 October test, with
`module_load` in place of the wrapper. The job loads the module. This exact
block and command ran the GROMACS quickstart on Blanca on 19 October 2026:
six replicates on A100 and L40S nodes, with nonbonded, PME, and bonded work
on the GPU.

```yaml
gromacs:
  gmx_binary: "gmx"
  module_load: "module load gcc/11.2.0 openmpi/4.1.1 gromacs/2024.2"
  gpu: true
  gpus: 1
  ntmpi: 1
  ntomp: 4
  memory: "8G"
```

```bash
ml slurm/blanca
pixi run -e build polyzymd submit \
    -c config.yaml \
    --engine gromacs \
    --preset blanca-shirts \
    --constraint "A40|A100|L40" \
    --replicates 1-3
```

**Alpine A100, 3 GPUs, real MPI.** If your own script runs
`mpirun -np 3 gmx_mpi mdrun ...` with its own GMXRC or PLUMED set-up, put
those parts in `mpi_launcher_flags` and `setup_commands`.

```yaml
gromacs:
  gmx_binary: "gmx_mpi"
  gpu: true
  gpus: 3
  ntmpi: 3
  ntomp: 4
  memory: "64G"
  module_load: "module load intel/2022.1.2 impi/2021.5.0 gromacs/2023.3"
  mpi_launcher_flags: "-np 3"
  env_exports:
    GMX_GPU_DD_COMMS: "true"
    GMX_GPU_PME_PP_COMMS: "true"
    GMX_FORCE_UPDATE_DEFAULT_GPU: "true"
  mdrun_flags: "-pme gpu -nb gpu -bonded gpu -npme 1 -gpu_id 012 -ntomp 4"
```

```bash
pixi run -e build polyzymd submit \
    -c config.yaml \
    --engine gromacs \
    --preset aa100 \
    --replicates 1-3
```

**Alpine MI100 (AMD), Singularity container.** `slurm_ntasks: 16` sets the
SLURM task count apart from the GROMACS rank count (`ntmpi: 3`).
`command_prefix` cannot hold shell variables such as `$PWD`. Singularity binds
the current folder, which is the run folder of the job, by default.

```yaml
gromacs:
  gmx_binary: "gmx"
  command_prefix: "singularity exec --rocm /projects/shared/gromacs-rocm.sif"
  gpu: true
  gpus: 3
  ntmpi: 3
  ntomp: 3
  slurm_ntasks: 16
  memory: "64G"
  module_load: "module load singularity"
  mdrun_flags: "-pme gpu -nb gpu -bonded gpu"
```

```bash
pixi run -e build polyzymd submit \
    -c config.yaml \
    --engine gromacs \
    --preset aa100 \
    --partition ami100 \
    --gpu-type mi100 \
    --replicates 1-3
```

**Alpine Amilan, CPU only.** `--partition` replaces the preset's partition.

```yaml
gromacs:
  gmx_binary: "gmx_mpi"
  ntmpi: 8
  ntomp: 8
  memory: "16G"
  module_load: "module load gcc/11.2.0 openmpi/4.1.1 gromacs/2024.2"
```

```bash
pixi run -e build polyzymd submit \
    -c config.yaml \
    --engine gromacs \
    --preset aa100 \
    --partition acpu \
    --qos cpu-normal \
    --time-limit 24:00:00 \
    --replicates 1-3
```

**Blanca GPU, Intel MPI, A40 or A100.** To pin the job to one node, add
`--nodelist <node>`.

```yaml
gromacs:
  gmx_binary: "gmx_mpi"
  gpu: true
  gpus: 3
  ntmpi: 3
  ntomp: 4
  memory: "64G"
  module_load: "module load intel/2022.1.2 impi/2021.5.0 gromacs/2023.3"
  mpi_launcher_flags: "-np 3 -genv I_MPI_FABRICS shm:tcp"
  env_exports:
    GMX_GPU_DD_COMMS: "true"
    GMX_GPU_PME_PP_COMMS: "true"
    GMX_FORCE_UPDATE_DEFAULT_GPU: "true"
  mdrun_flags: "-pme gpu -nb gpu -bonded gpu -npme 1 -gpu_id 012 -ntomp 4"
```

```bash
ml slurm/blanca
pixi run -e build polyzymd submit \
    -c config.yaml \
    --engine gromacs \
    --preset blanca-shirts \
    --constraint "A40|A100" \
    --email you@university.edu \
    --replicates 1-3
```

**Blanca CPU only, one CPU architecture.** `--constraint "cascadelake"` keeps
the job on nodes with that instruction set. `--time-limit 7-00:00:00` asks
for seven days, a common limit for long runs on condo partitions.

```yaml
gromacs:
  gmx_binary: "gmx_mpi"
  ntmpi: 8
  ntomp: 8
  memory: "16G"
  module_load: "module load gcc/11.2.0 openmpi/4.1.1 gromacs/2024.2"
```

```bash
ml slurm/blanca
pixi run -e build polyzymd submit \
    -c config.yaml \
    --engine gromacs \
    --preset blanca-shirts \
    --constraint "cascadelake" \
    --time-limit 7-00:00:00 \
    --replicates 1-3
```

## Related pages

- Simulation jobs: {doc}`hpc_slurm`
- Analysis jobs: {doc}`hpc_execution`
- GROMACS: {doc}`run_gromacs`
