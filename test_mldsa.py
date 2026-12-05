"""Tests for mldsa.py -- plain asserts, run: python3 test_mldsa.py"""
import mldsa

for param in ("ML-DSA-44", "ML-DSA-65", "ML-DSA-87"):
    pk, sk = mldsa.keygen(param, seed=bytes(range(32)))

    # NTT roundtrip sanity
    a = list(range(256))
    assert mldsa.intt(mldsa.ntt(a)) == [x % mldsa.Q for x in a]

    msg = b"post-quantum or bust"
    sig = mldsa.sign(sk, msg, param, rnd=b"\x01" * 32)

    # roundtrip
    assert mldsa.verify(pk, msg, sig, param), param

    # different message fails
    assert not mldsa.verify(pk, b"post-quantum or bust!", sig, param), param

    # tampered signature component (z) fails
    ctilde, z, h = sig
    z_bad = [row[:] for row in z]
    z_bad[0][0] = (z_bad[0][0] + 1) % mldsa.Q
    assert not mldsa.verify(pk, msg, (ctilde, z_bad, h), param), param

    # tampered challenge fails
    c_bad = bytes([ctilde[0] ^ 1]) + ctilde[1:]
    assert not mldsa.verify(pk, msg, (c_bad, z, h), param), param

    # tampered hint fails (flip one hint bit; if the sum exceeds omega the
    # verify rejects on the hint bound, otherwise on the challenge hash)
    h_bad = [row[:] for row in h]
    h_bad[0][0] ^= 1
    assert not mldsa.verify(pk, msg, (ctilde, z, h_bad), param), param

    # wrong key fails
    pk2, _ = mldsa.keygen(param, seed=b"\xff" * 32)
    assert not mldsa.verify(pk2, msg, sig, param), param

    # empty message works
    sig0 = mldsa.sign(sk, b"", param, rnd=b"\x02" * 32)
    assert mldsa.verify(pk, b"", sig0, param), param

    print(param, "OK")

print("all tests passed")
