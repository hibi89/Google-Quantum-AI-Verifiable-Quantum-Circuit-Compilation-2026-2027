# THIN PHASE

[Google Quantum AI — Verifiable Quantum Circuit Compilation](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation) · 2026–2027 · IL LABS

A compiler for the benchmark phase **exp(2πi / √x)**, for integer x from 1 through 3,133,452. The project changes the fusion benchmark only. DQI and chemistry use Google reference artifacts. The initial [한국어 설계도](BLUEPRINT.ko.md) predates the experiments.

## What changed

* Normalize x by leading zero pairs using the supplied arithmetic. The normalized mantissa M lies in [1,4).
* Use five fractional bits and two integer bits to address 96 occupied intervals. In each interval, select an integer slope around the secant, compensating the intercept for the truncation of every shifted partial product. Evaluate each fine bin at both ends. The approximate seed is constant within a bin and the target is monotone, so the end points suffice for this seed search.
* Feed the 15-bit seed into the reference Newton correction. Allocate scratch per stage, including the ten output-extension bits only after multiplication.
* Encode each binary digit of the shift by XORing every 2^b-th unary flag, starting at index 2^b−1. The parity equals floor(s / 2^b) mod 2. Apply four controlled rotations and undo each parity computation. Reverse the arithmetic after phasing.

## First measured build

| Quantity | Google reference | THIN PHASE v1 |
|---|---:|---:|
| Total qubits | 260 | 202 |
| Toffoli-like gates | 7,735 | 5,474 |
| Phase rotations | 37 | 37 |

The independent numerical model checked **3,133,452** inputs. Maximum relative error divided by tolerance was **0.734375** at x=1. The supplied simulator passed 512 smoke-test shots including restoration and cleanup. These are local checks. The final cost also depends on the smallest remaining absolute phase margin across the domain. No Kaggle leaderboard score is inferred.

## Reproduction

Use a clean Python 3.11 environment. Obtain the [official competition files](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/data) under a local folder named data. Retain the original verifiers and sample_submission folders. Then run the commands below.

~~~sh
python -m pip install -r requirements.txt
python package.py data submission.zip
python data/verifiers/invsqrt/verify_submission_invsqrt.py invsqrt.kmb --shots-per-x 64
~~~

The self-contained [Kaggle notebook](ThinPhase.ipynb) takes the mounted competition data and its bundled kickmix module. It defaults to a short simulator check after the exhaustive arithmetic pass. Switch FULL to True for the long simulator run. The notebook is provided for reproduction and has not been executed on Kaggle.

### Reproducibility and attribution

- The measured Windows build used the PyPI kickmix 1.0.0 package, NumPy 2.4.6, and Python 3.11.9. Running Google's reference inverse-square-root generator reproduced the reference circuit byte for byte. Its SHA-256 is `e2bf8eb64350a4460a271fc7f1d591ef125b1e276377e9a0f64b96ab3ca321e1`.
- The v1 inverse-square-root circuit SHA-256 is `3c2d4a4f4eb48f747438d7c3935c9ceefed3a15fac470cbb6d4d75f1b767c4ba`. ZIP timestamps and compression may vary.
- Google's Apache-2.0 verification helpers were accessed locally via [a public mirror](https://github.com/Joe-You-Know/google-verifiable-quantum-circuit-compilation/tree/d7cf915f1960d33a241dd9c6a906d9f8da88211b/verifiers). The inverse-square-root verifier and reference generators matched the Git blobs in [a second mirror](https://github.com/nhphan0505/verifiable-quantum-circuit/tree/main/verifiers). The local ZIP used the unmodified supplied DQI generator and the first mirror's sample_submission/dfthcsos files. Complete DQI and chemistry scoring is left to the official evaluation. No benchmark data or third-party binaries are redistributed in this repository.
- This work was developed with OpenAI Codex. Original source code is released under [Apache-2.0](LICENSE). Competition data remain subject to the organizer's [rules](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/rules).

