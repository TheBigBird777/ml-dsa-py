"""ML-DSA (FIPS 204) post-quantum signatures in pure stdlib Python.

Implements the FIPS 204 algorithms -- NTT arithmetic in the ring
Z_q[x]/(x^256 + 1) with q = 8380417, ExpandA / ExpandS / ExpandMask,
SampleInBall, Power2Round, Decompose, MakeHint / UseHint -- for all three
parameter sets (ML-DSA-44, ML-DSA-65, ML-DSA-87).

Keys and signatures are kept as Python objects (tuples of polynomial
coefficient lists) rather than the byte-packed encodings of FIPS 204
section 7; the arithmetic, sampling and rejection-sampling logic follow
the spec. Educational code: not constant-time, not audited.
"""

import hashlib
import os

Q = 8380417
N = 256
ZETA = 1753
D = 13  # dropped low bits of t

PARAMS = {
    "ML-DSA-44": dict(k=4, l=4, eta=2, tau=39, beta=78,
                      gamma1=1 << 17, gamma2=(Q - 1) // 88, omega=80,
                      ctilde_len=32),
    "ML-DSA-65": dict(k=6, l=5, eta=4, tau=49, beta=196,
                      gamma1=1 << 19, gamma2=(Q - 1) // 32, omega=55,
                      ctilde_len=48),
    "ML-DSA-87": dict(k=8, l=7, eta=2, tau=60, beta=120,
                      gamma1=1 << 19, gamma2=(Q - 1) // 32, omega=75,
                      ctilde_len=64),
}


# ---------------------------------------------------------------- NTT ----

def _bitrev8(x):
    return int("{:08b}".format(x)[::-1], 2)


_ZETAS = [pow(ZETA, _bitrev8(i), Q) for i in range(256)]


def ntt(a):
    """Forward NTT (FIPS 204 Alg. 41). Input/output coefficient lists."""
    a = a[:]
    k = 0
    length = 128
    while length > 0:
        for start in range(0, N, 2 * length):
            k += 1
            z = _ZETAS[k]
            for j in range(start, start + length):
                t = z * a[j + length] % Q
                a[j + length] = (a[j] - t) % Q
                a[j] = (a[j] + t) % Q
        length //= 2
    return a


def intt(a):
    """Inverse NTT (FIPS 204 Alg. 42)."""
    a = a[:]
    k = 256
    length = 1
    while length < N:
        for start in range(0, N, 2 * length):
            k -= 1
            z = (-_ZETAS[k]) % Q
            for j in range(start, start + length):
                t = a[j]
                a[j] = (t + a[j + length]) % Q
                a[j + length] = (t - a[j + length]) * z % Q
        length *= 2
    n_inv = 8347681  # 256^-1 mod q
    return [x * n_inv % Q for x in a]


def poly_add(a, b):
    return [(x + y) % Q for x, y in zip(a, b)]


def poly_sub(a, b):
    return [(x - y) % Q for x, y in zip(a, b)]


def vec_add(u, v):
    return [poly_add(a, b) for a, b in zip(u, v)]


def vec_sub(u, v):
    return [poly_sub(a, b) for a, b in zip(u, v)]


def mat_vec_mul_ntt(ahat, vhat):
    """Matrix (k x l, NTT domain) times vector (l, NTT domain)."""
    out = []
    for row in ahat:
        acc = [0] * N
        for aij, vj in zip(row, vhat):
            acc = [(x + a * b) % Q for x, a, b in zip(acc, aij, vj)]
        out.append(acc)
    return out


def centered(p):
    """Coefficients mapped to (-q/2, q/2]."""
    return [x - Q if x > Q // 2 else x for x in p]


def inf_norm(p):
    return max(abs(x) for x in centered(p))


def vec_inf_norm(v):
    return max(inf_norm(p) for p in v)


# ------------------------------------------------------------ sampling ----

def _shake_bytes(shake, nbytes):
    return shake.digest(nbytes)


def rej_ntt_poly(rho, i, j):
    """RejNTTPoly (FIPS 204 Alg. 30): uniform poly from SHAKE128."""
    s = hashlib.shake_128(rho + bytes([j]) + bytes([i]))
    buf = _shake_bytes(s, 3 * 840)  # generous; rejection rate is tiny
    out = []
    pos = 0
    while len(out) < N:
        if pos + 3 > len(buf):
            buf += _shake_bytes(s, len(buf) + 3 * 840)[len(buf):]
        v = buf[pos] | (buf[pos + 1] << 8) | (buf[pos + 2] << 16)
        v &= 0x7FFFFF
        pos += 3
        if v < Q:
            out.append(v)
    return out


def expand_a(rho, k, l):
    return [[rej_ntt_poly(rho, i, j) for j in range(l)] for i in range(k)]


def rej_bounded_poly(rho_prime, nonce, eta):
    """RejBoundedPoly (FIPS 204 Alg. 31): coefficients in [-eta, eta]."""
    s = hashlib.shake_256(rho_prime + nonce.to_bytes(2, "little"))
    buf = _shake_bytes(s, 512)
    out = []
    pos = 0
    while len(out) < N:
        if pos >= len(buf):
            buf += _shake_bytes(s, len(buf) + 512)[len(buf):]
        z = buf[pos]
        pos += 1
        for nib in (z & 0x0F, z >> 4):
            if len(out) >= N:
                break
            if eta == 2 and nib < 15:
                out.append(2 - (nib % 5))
            elif eta == 4 and nib < 9:
                out.append(4 - nib)
    return out


def expand_s(rho_prime, k, l, eta):
    s1 = [rej_bounded_poly(rho_prime, r, eta) for r in range(l)]
    s2 = [rej_bounded_poly(rho_prime, l + r, eta) for r in range(k)]
    return s1, s2


def expand_mask(rho_pp, kappa, l, gamma1):
    """ExpandMask (FIPS 204 Alg. 34): coefficients in (-gamma1, gamma1]."""
    c = 18 if gamma1 == (1 << 17) else 20
    polys = []
    for i in range(l):
        s = hashlib.shake_256(rho_pp + (kappa + i).to_bytes(2, "little"))
        need = (N * c + 7) // 8
        buf = _shake_bytes(s, need)
        acc = int.from_bytes(buf, "little")
        poly = []
        for idx in range(N):
            v = (acc >> (idx * c)) & ((1 << c) - 1)
            poly.append(gamma1 - v)
        polys.append(poly)
    return polys


def sample_in_ball(ctilde, tau):
    """SampleInBall (FIPS 204 Alg. 29): exactly tau coefficients +-1."""
    s = hashlib.shake_256(ctilde)
    buf = _shake_bytes(s, 8 + 256)
    signs = int.from_bytes(buf[:8], "little")
    c = [0] * N
    pos = 8
    for i in range(N - tau, N):
        j = buf[pos]
        pos += 1
        while j > i:
            j = buf[pos]
            pos += 1
        c[i] = c[j]
        c[j] = 1 - 2 * ((signs >> (i - (N - tau))) & 1)
    return c


# ------------------------------------------------- rounding / hints ----

def power2round(r):
    r %= Q
    r0 = r & ((1 << D) - 1)
    if r0 > (1 << (D - 1)):
        r0 -= 1 << D
    return (r - r0) >> D, r0


def decompose(r, gamma2):
    """Decompose (FIPS 204 Alg. 36) -> (r1, r0)."""
    alpha = 2 * gamma2
    rp = r % Q
    r0 = rp % alpha
    if r0 > alpha // 2:
        r0 -= alpha
    if rp - r0 == Q - 1:
        return 0, r0 - 1
    return (rp - r0) // alpha, r0


def high_bits(r, gamma2):
    return decompose(r, gamma2)[0]


def low_bits(r, gamma2):
    return decompose(r, gamma2)[1]


def make_hint(z, r, gamma2):
    return 1 if high_bits(r, gamma2) != high_bits(r + z, gamma2) else 0


def use_hint(h, r, gamma2):
    alpha = 2 * gamma2
    m = (Q - 1) // alpha
    r1, r0 = decompose(r, gamma2)
    if h == 0:
        return r1
    return (r1 + 1) % m if r0 > 0 else (r1 - 1) % m


# ------------------------------------------------------------- packing ----

def _bitpack(polys, bits):
    acc = 0
    nbits = 0
    out = bytearray()
    for p in polys:
        for c in p:
            acc |= (c % (1 << bits)) << nbits
            nbits += bits
            while nbits >= 8:
                out.append(acc & 0xFF)
                acc >>= 8
                nbits -= 8
    if nbits:
        out.append(acc & 0xFF)
    return bytes(out)


def _w1_pack(w1, gamma2):
    m = (Q - 1) // (2 * gamma2)
    bits = max(1, (m - 1).bit_length())
    return _bitpack(w1, bits)


# ------------------------------------------------------------ keygen -----

def keygen(param="ML-DSA-65", seed=None):
    """ML-DSA.KeyGen (FIPS 204 Alg. 1/19).

    Returns (pk, sk) as Python objects:
      pk = (rho, t1)          sk = (rho, K, tr, s1, s2, t0)
    """
    P = PARAMS[param]
    k, l, eta = P["k"], P["l"], P["eta"]
    if seed is None:
        seed = os.urandom(32)
    assert len(seed) == 32
    h = hashlib.shake_256(seed + bytes([k, l])).digest(128)
    rho, rho_p, K = h[:32], h[32:96], h[96:128]
    ahat = expand_a(rho, k, l)
    s1, s2 = expand_s(rho_p, k, l, eta)
    s1hat = [ntt(p) for p in s1]
    t = vec_add([intt(p) for p in mat_vec_mul_ntt(ahat, s1hat)], s2)
    t1, t0 = [], []
    for p in t:
        hi, lo = [], []
        for c in p:
            a, b = power2round(c)
            hi.append(a)
            lo.append(b)
        t1.append(hi)
        t0.append(lo)
    pk = (rho, t1)
    tr = hashlib.shake_256(rho + _bitpack(t1, 10)).digest(64)
    sk = (rho, K, tr, s1, s2, t0)
    return pk, sk


# -------------------------------------------------------------- sign -----

def sign(sk, msg, param="ML-DSA-65", rnd=None):
    """ML-DSA.Sign (FIPS 204 Alg. 2/20). Returns (ctilde, z, h)."""
    P = PARAMS[param]
    k, l = P["k"], P["l"]
    gamma1, gamma2, beta, tau = P["gamma1"], P["gamma2"], P["beta"], P["tau"]
    omega = P["omega"]
    rho, K, tr, s1, s2, t0 = sk
    ahat = expand_a(rho, k, l)
    s1hat = [ntt(p) for p in s1]
    s2hat = [ntt(p) for p in s2]
    t0hat = [ntt(p) for p in t0]
    mu = hashlib.shake_256(tr + len(msg).to_bytes(8, "little") + msg).digest(64)
    if rnd is None:
        rnd = os.urandom(32)
    rho_pp = hashlib.shake_256(K + rnd + mu).digest(64)
    kappa = 0
    while True:
        y = expand_mask(rho_pp, kappa, l, gamma1)
        kappa += l
        yhat = [ntt(p) for p in y]
        w = [intt(p) for p in mat_vec_mul_ntt(ahat, yhat)]
        w1 = [[high_bits(c, gamma2) for c in p] for p in w]
        ctilde = hashlib.shake_256(mu + _w1_pack(w1, gamma2)).digest(P["ctilde_len"])
        c = sample_in_ball(ctilde, tau)
        chat = ntt(c)
        cs1 = [intt([(a * b) % Q for a, b in zip(chat, s)]) for s in s1hat]
        z = vec_add(y, cs1)
        if vec_inf_norm(z) >= gamma1 - beta:
            continue
        cs2 = [intt([(a * b) % Q for a, b in zip(chat, s)]) for s in s2hat]
        r = vec_sub(w, cs2)
        r0 = [[low_bits(c, gamma2) for c in p] for p in r]
        if vec_inf_norm(r0) >= gamma2 - beta:
            continue
        ct0 = [intt([(a * b) % Q for a, b in zip(chat, s)]) for s in t0hat]
        if vec_inf_norm(ct0) >= gamma2:
            continue
        h = []
        total = 0
        for ri, cti in zip(r, ct0):
            row = []
            for rc, cc in zip(ri, cti):
                bit = make_hint(-cc, rc + cc, gamma2)
                row.append(bit)
                total += bit
            h.append(row)
        if total > omega:
            continue
        return ctilde, z, h


# ------------------------------------------------------------ verify -----

def verify(pk, msg, sig, param="ML-DSA-65"):
    """ML-DSA.Verify (FIPS 204 Alg. 3/21). Returns True/False."""
    P = PARAMS[param]
    k, l = P["k"], P["l"]
    gamma1, gamma2, beta, tau = P["gamma1"], P["gamma2"], P["beta"], P["tau"]
    rho, t1 = pk
    ctilde, z, h = sig
    if len(z) != l or vec_inf_norm(z) >= gamma1 - beta:
        return False
    if sum(sum(row) for row in h) > P["omega"]:
        return False
    ahat = expand_a(rho, k, l)
    tr = hashlib.shake_256(rho + _bitpack(t1, 10)).digest(64)
    mu = hashlib.shake_256(tr + len(msg).to_bytes(8, "little") + msg).digest(64)
    c = sample_in_ball(ctilde, tau)
    chat = ntt(c)
    zhat = [ntt(p) for p in z]
    az = mat_vec_mul_ntt(ahat, zhat)
    t1hat = [ntt([c * (1 << D) % Q for c in p]) for p in t1]
    ct1 = [[(a * b) % Q for a, b in zip(chat, t)] for t in t1hat]
    w_approx = [intt(poly_sub(a, b)) for a, b in zip(az, ct1)]
    w1 = []
    for p, hrow in zip(w_approx, h):
        w1.append([use_hint(hb, c, gamma2) for c, hb in zip(p, hrow)])
    ctilde2 = hashlib.shake_256(mu + _w1_pack(w1, gamma2)).digest(P["ctilde_len"])
    return ctilde2 == ctilde
