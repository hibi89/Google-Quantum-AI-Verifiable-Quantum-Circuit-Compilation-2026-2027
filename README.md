# THIN PHASE

[Google Quantum AI — Verifiable Quantum Circuit Compilation](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation) · 2026–2027 · IL LABS

A compiler for the benchmark phase **exp(2πi / √x)**, for integer x from 1 through 3,133,452. The project changes the fusion benchmark only. DQI and chemistry use Google reference artifacts. The initial [한국어 설계도](BLUEPRINT.ko.md) predates the experiments.

## What changed

* Normalize x by leading zero pairs using the supplied arithmetic. The normalized mantissa M lies in [1,4).
* Use five fractional bits and two integer bits to address 96 occupied intervals. In each interval, select an integer slope around the secant, compensating the intercept for the truncation of every shifted partial product. Evaluate each fine bin at both ends. The approximate seed is constant within a bin and the target is monotone, so the end points suffice for this seed search.
* Represent the 15-bit seed as y. Accumulate its 27-bit square from smallest to largest weight, with truncated cross terms. The squared tail below bit k is strictly below 2^(-2k), so the diagonal term can enter via XOR. Bound each row's carry span using the partial prefix.
* Compute a truncated product z ≈ M y² at 28 fractional bits. Instead of storing z in full, use the bottom 18 bits to form f = 1 + 2^-11 − z modulo 2^-10. The exhaustive arithmetic test checks that the full-precision subtraction on the truncated z is strictly inside this interval for every required input.
* Expand the Newton expression y(3−z) into (2−2^-11)y + yf, keeping the low product rows at 28 fractional bits. The unused high portion of the result register serves as clean scratch before the wide addition. The phase step includes the factor of one half.
* Encode each binary digit of the shift by XORing every 2^b-th unary flag, starting at index 2^b−1. The parity equals floor(s / 2^b) mod 2. Apply four controlled rotations and undo each parity computation. Reverse the arithmetic after phasing.

## Local measurements

| Quantity | Google reference | [v1](https://github.com/hibi89/Google-Quantum-AI-Verifiable-Quantum-Circuit-Compilation-2026-2027/tree/485824f) | v2 |
|---|---:|---:|---:|
| Total qubits | 260 | 202 | 157 |
| Toffoli-like gates | 7,735 | 5,474 | 3,418 |
| Phase rotations | 37 | 37 | 36 |
| Worst error / tolerance, numerical model | — | 0.734375 | 0.84375 |

The numerical model evaluated **3,133,452** inputs. The maximum occurred at x=1. V2 trades some unused error margin for a smaller circuit. For v1, 512 smoke shots passed. For v2, the supplied simulator passed 3,133,696 shots (one per input including 244 extra inputs), including phase error, input restoration and scratch cleanup. Its one-shot local circuit cost was 576,356.10. The standard local verification then passed all 200,540,928 shots (3,133,452 inputs × 64 repetitions). Worst error / tolerance was 0.84375 at x=1 and the measured cost was 576,356.10, matching the one-shot run. This is not a leaderboard result.

## Reproduction

Use a clean Python 3.11 environment. Obtain the [official competition files](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/data) under a local folder named data. Retain the original verifiers and sample_submission folders. Then run the commands below. The shorter one-shot check pads the domain by 244 because the simulator uses batches of 256. The final command uses the exact default domain and all 64 repetitions.

~~~sh
python -m pip install -r requirements.txt
python package.py data submission.zip
python data/verifiers/invsqrt/verify_submission_invsqrt.py invsqrt.kmb --shots-per-x 1 --max-x 3133696
python data/verifiers/invsqrt/verify_submission_invsqrt.py invsqrt.kmb --shots-per-x 64
~~~

The self-contained [Kaggle notebook](ThinPhase.ipynb) takes the mounted competition data and its bundled kickmix module. It defaults to a short simulator check after the exhaustive arithmetic pass. Switch FULL to True for the long simulator run. The notebook is provided for reproduction and has not been executed on Kaggle.

### Reproducibility and attribution

- The measured Windows build used the PyPI kickmix 1.0.0 package, NumPy 2.4.6, and Python 3.11.9. Running Google's reference inverse-square-root generator reproduced the reference circuit byte for byte. Its SHA-256 is `e2bf8eb64350a4460a271fc7f1d591ef125b1e276377e9a0f64b96ab3ca321e1`.
- The v2 inverse-square-root circuit SHA-256 is `b5de5c0decf0f9c8466cf574981755688a382d08108428f136efd1b3c8450b66`.
- The v1 inverse-square-root circuit SHA-256 is `3c2d4a4f4eb48f747438d7c3935c9ceefed3a15fac470cbb6d4d75f1b767c4ba`. ZIP timestamps and compression may vary.
- Google's Apache-2.0 verification helpers were accessed locally via [a public mirror](https://github.com/Joe-You-Know/google-verifiable-quantum-circuit-compilation/tree/d7cf915f1960d33a241dd9c6a906d9f8da88211b/verifiers). The inverse-square-root verifier and reference generators matched the Git blobs in [a second mirror](https://github.com/nhphan0505/verifiable-quantum-circuit/tree/main/verifiers). The local ZIP used the unmodified supplied DQI generator and the first mirror's sample_submission/dfthcsos files. Complete DQI and chemistry scoring is left to the official evaluation. No benchmark data or third-party binaries are redistributed in this repository.
- This work was developed with OpenAI Codex. Original source code is released under [Apache-2.0](LICENSE). Competition data remain subject to the organizer's [rules](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/rules).
