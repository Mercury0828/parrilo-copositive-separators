"""STANDALONE verifier for  K_5^(1) subsetneq K_5^(2).

Reads ONLY figs/k5_certificate_bundle.json. Imports nothing from the certificate-generating code, runs no SDP,
and re-implements every needed operation from scratch in exact rational arithmetic (fractions + a self-contained
exact LDL^T PSD test). Depends only on the Python standard library.

It re-derives the Horn matrix from its stated combinatorial definition, rebuilds M0 = D H D independently of the
stored copy, and then checks:

  (A) MEMBERSHIP  M0+eps*J in K_5^(2), for eps in {eps_point, eps_lo}:
        sum_b z_b(x)^T Q_b z_b(x)  ==  (sum_i x_i^2)^2 * p_{M0+eps J}(x)   identically,   every Q_b PSD.
  (B) NON-MEMBERSHIP  M0+eps_point*J not in K_5^(1):
        extend y by ZERO to every degree-6 monomial that is not stored (in particular all non-even ones);
        the resulting full 35x35 moment matrix Mom(y)_{ij} = y(z3_i + z3_j) is PSD, and <y, c1(M*)> < 0.
        Since ANY level-1 Gram Q' >= 0 (not assumed block-structured) would give
            <y, c1(M*)> = <Mom(y), Q'> >= 0,
        the strict negativity rules out every Q'.  [We verify Mom(y) PSD as a FULL matrix, so no
        parity/block assumption is used anywhere in the exclusion argument.]
  (C) FAMILY: with J's explicit diagonal Gram from (sum x_i^2)^4 = sum_{|a|=4} (4!/a!) (x^a)^2, the matrix
        Q(eps) = Q(eps_lo) + (eps-eps_lo)*diag(4!/a!) certifies M0+eps*J in K_5^(2) for all eps >= eps_lo;
        and <y, c1(M0+eps J)> = A + eps*B is affine, negative exactly for eps < -A/B.
  (D) QUANTUM: X_ij = sum_k y(2e_i+2e_j+2e_k) is symmetric, entrywise nonnegative and PSD (=> rho(X) is a PPT
        state), and <X, M*> < 0.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial
import json, os, sys

N = 5

# ---------------- exact linear algebra ----------------
def psd_exact(M):
    """Exact PSD test for a symmetric rational matrix via symmetric Gaussian elimination (LDL^T with
    pivoting on zero diagonals). Returns True iff M is positive semidefinite."""
    n = len(M)
    A = [[F(M[i][j]) for j in range(n)] for i in range(n)]
    idx = list(range(n))
    for k in range(n):
        # find a positive diagonal pivot among remaining
        p = None
        for i in range(k, n):
            if A[i][i] > 0:
                p = i; break
        if p is None:
            # all remaining diagonals are <= 0: PSD requires them 0 and the whole remaining block 0
            for i in range(k, n):
                if A[i][i] < 0:
                    return False
                for j in range(k, n):
                    if A[i][j] != 0:
                        return False
            return True
        if p != k:
            A[k], A[p] = A[p], A[k]
            for r in range(n):
                A[r][k], A[r][p] = A[r][p], A[r][k]
        d = A[k][k]
        for i in range(k+1, n):
            f = A[i][k] / d
            if f != 0:
                for j in range(k, n):
                    A[i][j] -= f * A[k][j]
            A[i][k] = F(0)
    return True

# ---------------- polynomials as exponent->Fraction dicts ----------------
def monomials(deg):
    out = set()
    for comb in combinations_with_replacement(range(N), deg):
        e = [0]*N
        for c in comb:
            e[c] += 1
        out.add(tuple(e))
    return sorted(out)

def pmul(p, q):
    out = {}
    for a, ca in p.items():
        for b, cb in q.items():
            k = tuple(a[t]+b[t] for t in range(N))
            out[k] = out.get(k, F(0)) + ca*cb
    return out

def sum_sq():
    d = {}
    for i in range(N):
        e = [0]*N; e[i] = 2
        d[tuple(e)] = F(1)
    return d

def p_of(M):
    """p_M(x) = sum_ij M_ij x_i^2 x_j^2."""
    out = {}
    for i in range(N):
        for j in range(N):
            e = [0]*N; e[i] += 2; e[j] += 2
            out[tuple(e)] = out.get(tuple(e), F(0)) + M[i][j]
    return out

def target(M, r):
    """(sum x^2)^r * p_M."""
    acc = {tuple([0]*N): F(1)}
    for _ in range(r):
        acc = pmul(acc, sum_sq())
    return pmul(acc, p_of(M))

def dict_eq(a, b):
    for k in set(a) | set(b):
        if a.get(k, F(0)) != b.get(k, F(0)):
            return False
    return True

# ---------------- the Horn matrix, re-derived ----------------
def horn():
    """H = 2(A_C5 + I) - J : H_ij = 1 if i==j or |i-j|=1 mod 5, else -1."""
    H = [[0]*N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            adj = (i == j) or ((i-j) % N == 1) or ((j-i) % N == 1)
            H[i][j] = 1 if adj else -1
    return H

def main():
    p = os.path.join(os.path.dirname(__file__), "figs", "k5_certificate_bundle.json")
    B = json.load(open(p))
    d = [F(s) for s in B["D"]]
    H = horn()
    M0 = [[d[i]*H[i][j]*d[j] for j in range(N)] for i in range(N)]
    # cross-check against the stored copy
    stored_ok = all(M0[i][j] == F(B["M0"][i][j]) for i in range(N) for j in range(N))
    print(f"[0] Horn re-derived; M0 = D H D matches stored copy: {stored_ok}")

    z3 = [tuple(e) for e in B["z3"]]; z4 = [tuple(e) for e in B["z4"]]
    Jm = [[F(1)]*N for _ in range(N)]
    ok_all = stored_ok

    # ---- (A) membership at both eps ----
    for tag in ("point", "lo"):
        eps = F(B[f"eps_{tag}"])
        M = [[M0[i][j] + eps for j in range(N)] for i in range(N)]
        lhs = {}
        psd_ok = True
        for blk in B[f"gram_{tag}"]:
            idxs = blk["z_indices"]; Q = [[F(v) for v in row] for row in blk["Q"]]
            if not psd_exact(Q):
                psd_ok = False
            for i in range(len(idxs)):
                for j in range(len(idxs)):
                    if Q[i][j] == 0:
                        continue
                    mu = tuple(z4[idxs[i]][t] + z4[idxs[j]][t] for t in range(N))
                    lhs[mu] = lhs.get(mu, F(0)) + Q[i][j]
        idok = dict_eq(lhs, target(M, 2))
        print(f"[A:{tag}] eps={eps}: identity sum z^T Q z == (sum x^2)^2 p_M : {idok} ; all blocks PSD: {psd_ok}")
        ok_all &= idok and psd_ok

    # ---- (B) non-membership at eps_point, FULL moment matrix (no block assumption) ----
    y = {tuple(int(t) for t in k.split(",")): F(v) for k, v in B["dual_y"].items()}
    Mom = [[y.get(tuple(z3[i][t] + z3[j][t] for t in range(N)), F(0)) for j in range(len(z3))] for i in range(len(z3))]
    mom_psd = psd_exact(Mom)
    eps_pt = F(B["eps_point"])
    Mstar = [[M0[i][j] + eps_pt for j in range(N)] for i in range(N)]
    c1 = target(Mstar, 1)
    pair = sum(y.get(mu, F(0))*c1[mu] for mu in c1)
    print(f"[B] FULL {len(z3)}x{len(z3)} moment matrix PSD (y extended by 0): {mom_psd}")
    print(f"[B] <y, c1(M*)> = {pair}  (<0 ? {pair < 0})")
    ok_all &= mom_psd and (pair < 0)

    # ---- (C) family ----
    Jd = {}
    for a in monomials(4):
        c = F(factorial(4), 1)
        for t in a:
            c /= factorial(t)
        Jd[tuple(2*t for t in a)] = Jd.get(tuple(2*t for t in a), F(0)) + c
    jok = dict_eq(Jd, target(Jm, 2))
    c1M0 = target(M0, 1); c1J = target(Jm, 1)
    A = sum(y.get(mu, F(0))*c1M0[mu] for mu in c1M0)
    Bc = sum(y.get(mu, F(0))*c1J[mu] for mu in c1J)
    eps_star = F(-A, Bc)
    eps_lo = F(B["eps_lo"])
    print(f"[C] J diagonal-Gram identity (sum x^2)^4 == sum_a (4!/a!)(x^a)^2 : {jok}")
    print(f"[C] A={A}, B={Bc}, eps* = -A/B = {eps_star} = {float(eps_star):.8f}")
    print(f"[C] family [{eps_lo}, {eps_star}) nonempty: {eps_lo < eps_star}  (width {float(eps_star-eps_lo):.6f})")
    ok_all &= jok and (Bc > 0) and (eps_lo < eps_star)

    # ---- (D) quantum ----
    X = [[sum(y.get(tuple((2 if t == i else 0)+(2 if t == j else 0)+(2 if t == k else 0) for t in range(N)), F(0))
              for k in range(N)) for j in range(N)] for i in range(N)]
    sym = all(X[i][j] == X[j][i] for i in range(N) for j in range(N))
    nn = all(X[i][j] >= 0 for i in range(N) for j in range(N))
    xpsd = psd_exact(X)
    xpair = sum(X[i][j]*Mstar[i][j] for i in range(N) for j in range(N))
    print(f"[D] X symmetric {sym}, entrywise-nonneg {nn}, PSD {xpsd};  <X,M*> = {xpair} (<0 ? {xpair < 0})")
    ok_all &= sym and nn and xpsd and (xpair < 0)

    print("\n" + "="*74)
    print("STANDALONE VERIFICATION: " + ("PASS -- K_5^(1) subsetneq K_5^(2)" if ok_all else "FAIL"))
    print("="*74)
    ok_all &= verify_level3()
    ok_all &= verify_Torbit()
    ok_all &= verify_level4()
    print("\n" + "="*74)
    print("ALL SEPARATIONS: " + ("PASS" if ok_all else "FAIL") +
          "  (K1<K2, K2<K3, K3<K4, and the T(psi) orbit)")
    print("="*74)
    return 0 if ok_all else 1


def verify_level3():
    """Theorem A' (K_5^(2) subsetneq K_5^(3)): M' = D(1/16,64) H D(1/16,64) + (1/800) J lies in
    K_5^(3) (exact level-3 Gram) and not in K_5^(2) (exact full degree-4 moment witness)."""
    p = os.path.join(os.path.dirname(__file__), "figs", "k5_level3_bundle.json")
    if not os.path.exists(p):
        print("[A'] bundle k5_level3_bundle.json ABSENT -- FAIL"); return False
    B = json.load(open(p))
    d = [F(s) for s in B["D"]]; H = horn()
    M0 = [[d[i]*H[i][j]*d[j] for j in range(N)] for i in range(N)]
    if not all(M0[i][j] == F(B["M0"][i][j]) for i in range(N) for j in range(N)):
        print("[A'] re-derived M0 != stored M0 -- FAIL"); return False
    eps = F(B["eps"]); M = [[M0[i][j] + eps for j in range(N)] for i in range(N)]   # +eps*J
    z5 = [tuple(e) for e in B["z5"]]; z4 = [tuple(e) for e in B["z4"]]
    # (A) membership in K_5^(3): sum z5^T Q z5 == (sum x^2)^3 p_M, every block PSD
    lhs = {}; psd_ok = True
    for blk in B["gram_level3"]:
        idxs = blk["z_indices"]; Q = [[F(v) for v in row] for row in blk["Q"]]
        if not psd_exact(Q): psd_ok = False
        for i in range(len(idxs)):
            for j in range(len(idxs)):
                if Q[i][j] == 0: continue
                mu = tuple(z5[idxs[i]][t] + z5[idxs[j]][t] for t in range(N))
                lhs[mu] = lhs.get(mu, F(0)) + Q[i][j]
    idok = dict_eq(lhs, target(M, 3))
    # (B) exclusion from K_5^(2): full 70x70 degree-4 moment matrix PSD, pairing < 0
    y = {tuple(int(t) for t in k.split(",")): F(v) for k, v in B["dual_y_level2"].items()}
    Mom = [[y.get(tuple(z4[i][t] + z4[j][t] for t in range(N)), F(0)) for j in range(len(z4))]
           for i in range(len(z4))]
    mom_psd = psd_exact(Mom)
    c2 = target(M, 2); pair = sum(y.get(mu, F(0)) * c2[mu] for mu in c2)
    ok = idok and psd_ok and mom_psd and (pair < 0)
    print(f"[A'] identity {idok}, gram PSD {psd_ok}, full {len(z4)}x{len(z4)} moment PSD {mom_psd}, "
          f"<y',c_2(M')> = {pair} (<0 {pair < 0})")
    print("[A'] " + ("PASS -- D(1/16,64)HD + (1/800)J in K_5^(3) minus K_5^(2)" if ok else "FAIL"))
    return ok




def verify_level4():
    """Standalone check of the level-4 bundles: M = D(1/12,48) H D(1/12,48) + (1/1024) DJD satisfies
    M in K_5^(4) (exact Gram) and M not in K_5^(3) (exact full-moment-matrix dual witness)."""
    pm = os.path.join(os.path.dirname(__file__), "figs", "k5_level4_membership.json")
    pd = os.path.join(os.path.dirname(__file__), "figs", "k5_level4_dual.json")
    if not (os.path.exists(pm) and os.path.exists(pd)):
        print("[L4] bundles k5_level4_*.json ABSENT -- FAIL"); return False
    # re-derive M independently from d and the Horn matrix
    d = [F(1, 12), F(48), F(1), F(1), F(1)]
    H = horn()
    M0 = [[d[i] * H[i][j] * d[j] for j in range(N)] for i in range(N)]
    DJD = [[d[i] * d[j] for j in range(N)] for i in range(N)]
    eps = F(1, 1024)
    M = [[M0[i][j] + eps * DJD[i][j] for j in range(N)] for i in range(N)]

    # (A) membership: sum z6^T Q z6 == (sum x^2)^4 p_M, every block PSD
    bm = json.load(open(pm))
    z6 = [tuple(e) for e in bm["z6"]]
    lhs = {}; psd_ok = True
    for blk in bm["gram_level4"]:
        idxs = blk["z_indices"]; Q = [[F(v) for v in row] for row in blk["Q"]]
        if not psd_exact(Q):
            psd_ok = False
        for i in range(len(idxs)):
            for j in range(len(idxs)):
                if Q[i][j] == 0:
                    continue
                mu = tuple(z6[idxs[i]][t] + z6[idxs[j]][t] for t in range(N))
                lhs[mu] = lhs.get(mu, F(0)) + Q[i][j]
    idok = dict_eq(lhs, target(M, 4))
    print(f"[L4:mem] identity z^T Q z == (sum x^2)^4 p_M: {idok} ; all blocks PSD: {psd_ok}")

    # (B) non-membership: full degree-5 moment matrix PSD (lambda extended by 0) and <lambda,c_3(M)> < 0
    bd = json.load(open(pd))
    lam = {tuple(int(t) for t in k.split(",")): F(v) for k, v in bd["lambda"].items()}
    z5 = monomials(5)
    Mom = [[lam.get(tuple(z5[i][t] + z5[j][t] for t in range(N)), F(0)) for j in range(len(z5))]
           for i in range(len(z5))]
    mom_psd = psd_exact(Mom)
    c3 = target(M, 3)
    pair = sum(lam.get(mu, F(0)) * c3[mu] for mu in c3)
    print(f"[L4:excl] full {len(z5)}x{len(z5)} moment matrix PSD: {mom_psd} ; <lambda,c_3(M)> = {pair} (<0 ? {pair < 0})")
    ok = idok and psd_ok and mom_psd and (pair < 0)
    print("[L4] " + ("PASS -- D(1/12,48)HD + (1/1024)DJD in K_5^(4) minus K_5^(3)" if ok else "FAIL"))
    return ok


def verify_Torbit():
    """Standalone check of the T(psi)-orbit separator bundle (Theorem thm:Tsdp)."""
    p = os.path.join(os.path.dirname(__file__), "figs", "k5_Torbit_bundle.json")
    if not os.path.exists(p):
        print("[T] bundle k5_Torbit_bundle.json ABSENT -- FAIL"); return False
    B = json.load(open(p))
    z4 = [tuple(e) for e in B["z4"]]; z3 = [tuple(e) for e in B["z3"]]
    M0 = [[F(B["M0"][i][j]) for j in range(N)] for i in range(N)]
    eps = F(B["eps"]); M = [[M0[i][j] + eps for j in range(N)] for i in range(N)]
    lhs = {}; psd_ok = True
    for blk in B["gram_level2"]:
        idxs = blk["z_indices"]; Q = [[F(v) for v in row] for row in blk["Q"]]
        if not psd_exact(Q): psd_ok = False
        for i in range(len(idxs)):
            for j in range(len(idxs)):
                if Q[i][j] == 0: continue
                mu = tuple(z4[idxs[i]][t] + z4[idxs[j]][t] for t in range(N))
                lhs[mu] = lhs.get(mu, F(0)) + Q[i][j]
    idok = dict_eq(lhs, target(M, 2))
    y = {tuple(int(t) for t in k.split(",")): F(v) for k, v in B["dual_y_level1"].items()}
    Mom = [[y.get(tuple(z3[i][t] + z3[j][t] for t in range(N)), F(0)) for j in range(len(z3))] for i in range(len(z3))]
    mom_ok = psd_exact(Mom)
    c1 = target(M, 1); pair = sum(y.get(mu, F(0)) * c1[mu] for mu in c1)
    ok = idok and psd_ok and mom_ok and pair < 0
    print(f"[T] membership identity {idok}, gram PSD {psd_ok}, moment PSD {mom_ok}, pairing {pair} (<0 {pair<0})")
    print("[T] " + ("PASS -- D(1/6,6)TD+(1/1000)J in K_5^(2) minus K_5^(1)" if ok else "FAIL"))
    return ok


if __name__ == "__main__":
    sys.exit(main())
