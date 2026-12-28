# Running GermlineCNVCaller on a GPU (PyTorch/CUDA backend)

This branch (`gcnv-pytorch-cuda`) adds an optional PyTorch backend to gCNV (`gcnvkernel`). It covers the denoising
model's ADVI step, the log copy number emission sampler, and the HHMM copy number / interval class caller.
PyTensor is still the default. Nothing runs on the GPU unless you ask for it.

## 1. Set up the environment

Requirements: an NVIDIA GPU and a driver that supports CUDA 12.0 or newer.

```bash
./gradlew localDevCondaEnv          # creates the conda env "gatk-cuda" (CUDA 12.0 build of PyTorch 2.1.0)
source activate gatk-cuda
python -c "import torch; print(torch.cuda.is_available())"   # should print True
```

Docker: the image keeps the environment name `gatk`. The build sets `CONDA_OVERRIDE_CUDA=12.0`, so it needs no GPU.
Run the container with GPU access:

```bash
docker run --gpus all <image> gatk GermlineCNVCaller ...
```

## 2. Turn on the PyTorch backend

| Variable | Values | Default | Effect |
|---|---|---|---|
| `GCNV_BACKEND` | `pytensor`, `pytorch` | `pytensor` | `pytorch` selects the PyTorch ADVI step, emission sampler and HMM caller |
| `GCNV_DEVICE` | `cpu`, `cuda` | `cuda` if available, else `cpu` | Device used by the PyTorch backend |
| `GCNV_BLOCK` | integer | `0` (all intervals) | Intervals per gradient block in ADVI. Lower it if the GPU runs out of memory |
| `GCNV_HMM_SAMPLES` | integer | `16` | Samples the HMM caller handles at once. Lower it to use less GPU memory |

```bash
export GCNV_BACKEND=pytorch
export GCNV_DEVICE=cuda
```

## 3. Run the usual gCNV workflow

The GATK command lines do not change. The Python subprocess inherits the variables.

```bash
# 1. Collect read counts (CPU)
gatk CollectReadCounts -I sample.bam -L intervals.interval_list \
    --interval-merging-rule OVERLAPPING_ONLY -O sample.counts.hdf5

# 2. Cohort mode: build the model (GPU)
gatk GermlineCNVCaller --run-mode COHORT -L intervals.interval_list \
    --interval-merging-rule OVERLAPPING_ONLY \
    -I s1.counts.hdf5 -I s2.counts.hdf5 ... \
    --contig-ploidy-calls ploidy-calls --annotated-intervals annotated.tsv \
    --output out --output-prefix cohort

# 3. Case mode: call samples against that model (GPU)
gatk GermlineCNVCaller --run-mode CASE -I case.counts.hdf5 \
    --contig-ploidy-calls ploidy-calls --model out/cohort-model \
    --output out --output-prefix case

# 4. Post-process (CPU)
gatk PostprocessGermlineCNVCalls --model-shard-path out/cohort-model ... \
    --calls-shard-path out/case-calls ... --contig-ploidy-calls ploidy-calls \
    --sample-index 0 --output-genotyped-intervals g.vcf.gz --output-genotyped-segments s.vcf.gz
```

`DetermineGermlineContigPloidy` still runs on the PyTensor path. Only `GermlineCNVCaller` uses the new backend.
For a large cohort, shard the intervals with `IntervalListTools --scatter-count N` and run one
`GermlineCNVCaller` per shard. If you share one GPU, run only a few shards at a time.

## 4. Check it is using the GPU

- Run `nvidia-smi` while the tool runs. A `python` process should hold GPU memory.
- With `GCNV_BACKEND=pytorch` and `GCNV_DEVICE=cuda` set explicitly, a missing GPU or a CUDA mismatch causes an error. It does not fall back to the CPU.
- To compare the backends, run the same inputs with `GCNV_BACKEND=pytensor` and use a fixed seed (`--random-seed`).

## 5. Troubleshooting

- **`torch.cuda.is_available()` is False:** check the driver with `nvidia-smi`. In Docker, check that `--gpus all` is set.
  Check that the environment is `gatk-cuda`. A CPU-only PyTorch build gives the same result.
- **CUDA out of memory:** lower `GCNV_BLOCK` (for example `2000`) and `GCNV_HMM_SAMPLES` (for example `4`).
- **Run on the CPU with PyTorch:** `GCNV_DEVICE=cpu`.
- **Go back to the original behavior:** unset `GCNV_BACKEND`, or set it to `pytensor`.

## Validation status

According to the commit messages, on a 48-sample, 11,686-interval slice with seed 1984 the CNV calls and the segment and interval
VCFs matched the PyTensor run. Emission sampling took 13 s instead of 90 s. The caller matched on a toy problem to 6e-15.
Treat the backend as experimental and compare results on your own data before relying on it.
