# Reproduction Guide

This package certifies positive quantum capacity of the single-qubit depolarizing channel at total nonidentity Pauli error probability $p = 4149/20000 = 0.20745$, proving
$$p_0 \;\in\; \left[\frac{4149}{20000},\; \frac{1}{4}\right], \qquad 1.307086063 \times 10^{-708} \;\le\; Q(\mathcal{D}_{4149/20000}) \;\le\; \frac{120453}{1000000}.$$

## 1. Requirements
- Python 3.12+, NumPy, and `mpmath` (or Docker with the pinned image `oma-physics-run:ba0c7bb96b07`).
- Recommended limits: 1 CPU core, 2 GiB RAM (observed peak RSS: `275 MiB`; wall time: `~243 s`).

## 2. Offline Docker Verification (Recommended)
From the repository root (containing `verifier/`):
```sh
docker run --rm --pull never --network none --cpus 1 --memory 2g --memory-swap 2g \
  --read-only --pids-limit 128 --cap-drop ALL --security-opt no-new-privileges \
  -v "$PWD/verifier:/work:ro" -w /work oma-physics-run:ba0c7bb96b07 \
  timeout 600 python -I run.py
```

Expected key output fields:
- `"interval": ["4149/20000", "1/4"]`
- `"decoded_block_Ic_bits": ["1307086063/10^117", "6535430737/(5*10^117)"]` (approx. `[1.307086063, 1.3070861474] x 10^-108 bits > 0`)
- `"rate_upper_bound": "120453/1000000"`

## 3. Direct Local Python Verification
```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I verifier/run.py
```

## 4. Integrity Verification
```sh
sha256sum -c SHA256SUMS
```

## 5. Building the Manuscript PDF
```sh
pdflatex -interaction=nonstopmode paper.tex
pdflatex -interaction=nonstopmode paper.tex
```
