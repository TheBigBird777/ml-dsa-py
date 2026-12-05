# ml-dsa-py

ML-DSA — the FIPS 204 post-quantum signature standard (the standardised
form of CRYSTALS-Dilithium) — implemented from the spec in pure,
stdlib-only Python. All three parameter sets: **ML-DSA-44, ML-DSA-65
(default), ML-DSA-87**.

## Usage

```python
import mldsa

pk, sk = mldsa.keygen("ML-DSA-65")          # or "ML-DSA-44" / "ML-DSA-87"
sig = mldsa.sign(sk, b"release the build", "ML-DSA-65")
assert mldsa.verify(pk, b"release the build", sig, "ML-DSA-65")
assert not mldsa.verify(pk, b"release something else", sig, "ML-DSA-65")
```

Run the tests:

```
python3 test_mldsa.py
```

## What's implemented

The real FIPS 204 machinery, not a sketch:

- NTT / inverse NTT in `Z_q[x]/(x^256 + 1)`, `q = 8380417`, `zeta = 1753`
- `ExpandA` (SHAKE128 + RejNTTPoly), `ExpandS` (RejBoundedPoly),
  `ExpandMask`, `SampleInBall`
- `Power2Round`, `Decompose`, `MakeHint` / `UseHint`
- The full rejection-sampling signing loop with all four checks
  (`||z||`, low bits of `w - c*s2`, `||c*t0||`, hint count vs `omega`)
- Per-set parameters straight from FIPS 204 Table 1 (k, l, eta, tau,
  beta, gamma1, gamma2, omega, challenge length)

## Honest limits

- **Encodings differ from the spec.** FIPS 204 §7 defines byte-packed
  key/signature formats; this code passes keys and signatures around as
  Python tuples of coefficient lists. The arithmetic and sampling are
  the spec's; the wire format is not, so it does not interoperate with
  real ML-DSA implementations and has no known-answer-test byte
  compatibility.
- **Not constant-time.** Python bignum arithmetic and rejection loops
  leak timing. Do not sign real secrets with it.
- **Not audited.** It is a study implementation: correct enough to learn
  from and test ideas against, not a production library.
- Signing uses a caller-suppliable random `rnd` (hedged mode, as in the
  spec); pass a fixed `rnd` only in tests.

## Support

If this project saved you time, you can support its development on Ko-fi: https://ko-fi.com/shirebound
