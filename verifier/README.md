# Offline qubit depolarizing-channel certificate

Run the following from this directory, using the locally available image. The certificate consists of `run.py` and `claim.json`. The container reads only those files. Python 3.12, NumPy and mpmath are the only software dependencies beyond Docker.

```sh
timeout 590s docker run --rm --pull=never --network none --cpus 1 \
  --memory 2g --memory-swap 2g --read-only \
  -e OMP_NUM_THREADS=3 -e OPENBLAS_NUM_THREADS=3 \
  -e MKL_NUM_THREADS=3 -e RAYON_NUM_THREADS=3 -e PYTHONDONTWRITEBYTECODE=1 \
  --mount "type=bind,src=$PWD,dst=/verify,readonly" -w /verify \
  oma-physics-run:ba0c7bb96b07 python3 -O run.py
```

Success prints one JSON object. `interval` encloses the unassisted zero-capacity threshold under total nonidentity Pauli error probability (p). `decoded_block_Ic_bits` encloses coherent information **after** the receiver at the exact finite block length in the claim. `Q_interval_qubits_per_use` gives a capacity lower bound from the decoded state divided by that length and a flagged-extension upper bound. Each endpoint is an exact rational string. A failed positivity or enclosure check exits with an error. The verifier performs the matrix calculation on an integer grid and evaluates entropy with directed interval logarithms.

The proof spells out the receiver, the finite-population error bound, all numerical error budgets, and the dated priority comparison. [Proof report](../PROOF_REPORT.md) · [Recorded run](../receipts/offline-docker.txt) · [Run with image and input hashes and resource measurements](../receipts/replay.sh)

