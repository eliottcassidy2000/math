# Twin sandwiches: from the 5 reflection to a compatible Pascal wheel

## Two different midpoint marks

At 5, reflection sends 1↔9, 2↔8 and 3↔7: 1+9=3+7=10, and 9−8=1 is Mihăilescu's unique consecutive pair of nontrivial perfect powers ([Liu–Mihăilescu](https://webbut.unitbv.ro/index.php/Series_III/article/download/8768/6170/17457#page=1)). The translate by 100 gives 101,103,107,109 about 105, preserving offset geometry, not primality or the perfect powers. At 5 there is one actual outer twin pair (3,5) centered at 4 and one at 6 (5,7); the reflected four-point stencil at 5 still has the defect 1. As proposed twin **centers**, 2,4,8 give (1,3),(3,5),(7,9): only 4 works. In the signed six-rail stencil −7,−1,5 are simply three consecutive left-rail offsets; reflection sends this rail to the right rail. As numerators 3n+c for odd n=2j+1, their first halves are 3j−2,3j+1,3j+4; further Collatz / 3x−1 halving is guarded and is not translation-equivariant. For the archive's separate odd-square bracket test, the candidates {2,3,11} remain exactly the primes p sharing ((2n−1)^2,(2n+1)^2] with 2p: the first two brackets give 2,3 and 11; from n≥3 the endpoint ratio is at most 49/25<2. Here 5 and 2·5 straddle the first endpoint 9. The bracket is not a twin filter.

For twins beyond (3,5), write centers 6k. Two adjacent centers 6k,6k+6 form the quartet 6k+{−1,1,5,7}, centered at 6k+3. If all four primes exceed 5, their center is 15 mod30: mod5 the four offsets ±2,±4 exhaust the nonzero residues; parity and mod3 supply the other constraints. Right here the twin-center mask modulo 5 is k in {0,2,3}; the adjacent-twin mask is k=2. This proves no run of three consecutive twin centers after the exceptional run 6,12,18 (for k≥2 all eligible endpoints exceed 5). The first all-prime quartet centered at 15 includes 11; the one at 105 is the first quartet with all four >11. The thinned quartet wheel does not assert which of its centers work.

For the requested joint finite chart, 6k modulo 8 gives k mod4, modulo 9 gives k mod3, modulo 10 gives k mod5, and modulo 11 gives k mod11. At 11 the twin excludes k=±2; the quartet excludes {1,2,8,9}. Hence there are 324 twin and 84 quartet classes of k mod660, with unrestricted tags modulo 4 and 3. The core wheel mod55 has 27 and 7 cells. Actual scan with 6k+7≤10^6: 8,168 twin hits and 166 quartet hits, in each case precisely two exceptions to its wheel at 6k=6 and 12, due to a divisor equal to the tested prime. The first spurious wheel hits occur at 6k=48 and 42 respectively.

## Exact tower and Pascal intertwiners

Let M be any squarefree product of primes ≥5. Write T_M(k) for survival of the two forms 6k±1 at every p|M, and Q_M(k) for the four-form stencil, as binary vectors. Under CRT these are tensor products of local T_p,Q_p. Let S_p f(k)=f(k+1), J_p f the constant vector with value sum(f) in F2, and
`B_p = I + S_p + J_p`.

The two excluded twin residues are disjoint from their unit translate: their difference is ±1/3, not ±1 modulo p≥5. Consequently at each site where one twin test fails the other passes, and the Boolean AND is exactly Q_p=1+T_p+S_pT_p. Since T_p has odd sum p−2, Q_p=B_p T_p. B_p acts identically on constants, and as I+S_p on the even-parity subspace. There it is invertible: its only kernel on the full space before adding J_p consists of constants, and p is odd. Thus B_M=⊗ B_p is invertible and B_MT_M=Q_M. It commutes with the global shift S_M (the simultaneous shift in CRT coordinates), hence with Pascal D_M=I+S_M and geometric Rule 90 S_M⁻¹+S_M.

For M|N, let π be parity summation over the fibers, not coordinate restriction. Then π S_N=S_M π and π B_N=B_M π: each B_p preserves the total bit. Also πT_N=T_M and πQ_N=Q_M, since every discarded factor has odd mass p−2 or p−4. This gives commuting arithmetic/dynamics squares at every odd squarefree stage. Inserting neutral even-size tags without marking them is different: forgetting all CRT tags mod12 by parity summation kills the signal.

A sharper rank claim: on a nontrivial p-th root z in characteristic 2, the transform of T_p is the sum of two monomials with different p-exponents, hence nonzero. At z=1 it is 1. For Q_p it is nonzero by invertibility of B_p. Over a splitting field the CRT tensor therefore has nonzero coefficient at *every* cyclic character for either input. The translates of each mask span the entire M-dimensional space, and the translates after one D_M span the M−1 even-parity directions. In particular at M=55 the two post-first-fold traces have the same exact **temporal** period 1,048,575 and spatial period 55. Proof of the temporal claim: 2^20≡1 mod55 gives D^(2^20)=D by Frobenius; for both masks exponent 1,048,575 returns Df and all five prime-factor reductions fail. The exact check is below. Already at stage p=5 the quartet occupies one residue; sparse support is not low cyclic rank.

```python
M = 55
mask = (1 << M) - 1
def power(x, n):
    s = 1
    while n:
        if n & 1:
            x ^= ((x >> s) | (x << (M - s))) & mask
        n //= 2
        s = 2*s % M
    return x
for offsets, count in [((-1,1),27),((-1,1,5,7),7)]:
    w = sum(1 << k for k in range(M)
            if all((6*k+j)%p for p in (5,11) for j in offsets))
    assert w.bit_count() == count
    v = power(w, 1)
    L = 2**20-1
    assert power(v,L) == v
    assert all(power(v,L//p) != v for p in (3,5,11,31,41))
```

## Which topology and which tape?

The compatible supports give the compact product of allowed residue sets. It is nonempty and perfect (every finite cylinder has multiple later lifts), with empty interior in the ambient product and zero Haar measure by divergence of the prime reciprocal sum. The associated F2 pushforwards define consistent values for clopen cylinders. This is a concrete tower with an intertwiner, not an absolute shtuka. On the diagonal integers the twin limit contains only k=0 (the two unit values −1 and 1), and the quartet limit is empty: each form is coprime to 6, so every nonunit value has a prime divisor ≥5, including the tested prime itself. A reduced set with finitely many deleted prime coordinates is different at every cutoff. The actual prime-distribution input must handle primality, equality exceptions and moving cutoffs.

### A critical-tournament deletion read really is a Pascal fold

Use the standard cyclic tournament C_M, where M=2m+1≥5 and i→j iff j−i is in 1,…,m ([Schmerl–Trotter's critical family](https://www.sciencedirect.com/science/article/pii/0012365X9390516V)). For completeness a proper module with ≥2 vertices must lie in one of the two semicircular intervals seen from any outside vertex. In coordinates taking that interval as [1,m], let a<b be its extreme marked module positions. The outside vertex a+m+1 sees them differently, a contradiction. But deleting u makes {u+m,u+m+1} a module: those consecutive vertices have no other distinguishing vertex. Contracting the pair gives C_(M−2) in the remaining cyclic order: every vertex has m−1 out-neighbors and they remain a consecutive forward interval. This is an actual critical deletion and recursive contraction.

For a binary vertex mark f, the natural read "did the forced pair split?" after deleting u is precisely f(u+m)+f(u+m+1) mod2. All such reads form one Pascal fold, since this is S^m D f; the reads determine the mark up to global complement, and the total parity (on odd M) resolves that ambiguity. The 55-wheel twin and quartet have 40 and 14 split deletions respectively. The support lacks any nontrivial rotation, even though the unmarked tournament has cyclic symmetry. Midpoint reflection reverses the tournament orientation while preserving the relevant marks (k→−k for twins and k→−k−1 for quartets). The equality is for parallel reads across all single-vertex deletions; iterating D is not the same operation as contracting recursively on one path. Geometric Rule 90 is S⁻¹D².

The parity-summation maps above are maps of signals, not tournament deletions. Also the wheel tape is indexed by *all candidate centers k*, while Gilbreath is indexed by *consecutive actual primes*. Pascal XOR applies to both binary reductions; no passage between those indices or recovery of integer fold heights has been proved.

Atlas used: [Founding structures, A02/A04/A08](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) supplies centered rails and the Catalan distinction; [prime-residue OR and Pascal pulses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md) supplies the Boolean-to-Pascal test and its lift caveat; [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) distinguishes a closed wheel from a prime-gap tape.
