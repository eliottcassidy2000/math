# Collatz parity: no one-zero uniform image, no primitive binary length <=35, and the start-one cutoff 141

2026-12-22. Both signed shortcut maps T_sigma(x)=x/2 for even x, (3x+sigma)/2 for odd x, sigma in {+1,-1}. All trajectories considered are positive integers, nonperiodic (hence no repeated state). This is a restriction on a concrete class of possible parity words, not a proof of Collatz or a classification of arbitrary automatic words. Extends [Hardy's repeated-prefix obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797957616574579) and Riemann's [length<=17 primitive binary substitution exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1797957945043179). No density hypothesis on integer seeds or no-descent guard.

**Theorem.** A parity tail of a nonperiodic positive signed orbit cannot be a fixed-point tail of a primitive binary uniform substitution of length L<=35. More strongly, for ANY L, the image of 1 must contain at least two zeros; if the underlying fixed point begins with 1 then this image must contain at least eight zeros, so L>=142. These statements concern the underlying two-letter source alphabet, not an arbitrary coding of a larger alphabet.

## 1. Dyadic collision, growth and inflating repeats

Identical length-m parity words at distinct orbit states imply their difference is divisible by 2^m (elementary: the identical affine compositions have slope 3^r/2^m with integral outputs; 3 is odd). This is the classical parity-vector bijection; see [Lagarias's survey, §2.2](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf). For positive x, T_sigma(x)+1 <= (3/2)(x+1). Therefore if parity words of length m agree at indices i<j,
  2^m <= |x_j-x_i| < (x_0+1)(3/2)^j.
This strengthens the unrestricted repetition bound, and in conjunction with [the archived occupancy theorem](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/05-knowledge/results/session307_symmetry_and_collatz_20261113/PARITY_COMPLEXITY.md) gives liminf p(m)/m >= 1/log2(3/2)>1.7. Thus no aperiodic parity tape of slope 1 (e.g. Sturmian or quasi-Sturmian), even without a density assumption. A repeated suffix at fixed shift satisfies the same asymptotic bound.

For a nonperiodic positive integer trajectory all states are distinct. Hence
 log2 x_N=log2 x_0+R_N log2(3)-N+O(log(N+1)),
since sum_{j<N}1/x_j <= harmonic_N, and odd-step log correction abs(log2(1+sigma/(3x_j)))<= C/x_j. If odd density rho exists, write lambda=rho log2 3−1; lambda>=0 (otherwise eventually x_N<1). If the parity tape is a fixed shift of a primitive uniform substitution word w of length L, any repeated source factor of length m in w at indices i<j inflates to identical factors of length m L^k at i L^k and j L^k. When i=0 and the shift is r>0, discard r symbols at the beginning of both factors (length m L^k-r); otherwise for large k both start beyond the fixed shift. The divisibility and log-height asymptotic, divided by L^k, give the central guard-free obstruction
                       m <= lambda j.                 (1)
This also holds for uniform source letters on a larger finite alphabet followed by a letter coding, if density exists; repeat the actual source factor, not just two output letters.

For binary primitive substitution denote A=#ones in sigma(0), C=#zeros in sigma(1); both >=1. The letter density rho=A/(A+C). For completeness, in a complete level-k block sigma^k(a), its one density obeys the affine update v -> A/L+(1-(A+C)/L)v. Primitivity gives abs(1-(A+C)/L)<1. For arbitrary prefixes, partition into level-k blocks and one remainder, then take k to infinity after prefix size: rho is the same limit. No assumption of random digit frequencies.

The first three letters give a repeated symbol at j<=2, m=1, hence lambda>=1/2 and
                       A >= (3/(2 log2(3)-3)) C.       (2)
Equivalently A/C >= 1.5/(log2 3-1.5) >17.65. As A<=L, this is Riemann's cutoff L>=18. Also lambda<=log2(3/2)<2/3. This forces the first two symbols unequal, and the first three NONalternating: if 010 or 101 then either positions0 and2 repeat a length-two factor, or positions2 and3 or 0 and3 repeat one, by inspecting the next two letters. Such repeat with m=2,j<=3 violates (1). Thus w begins 011 or 100. If w begins 100, repeating 00 at j2 or 10 at j3 or 01 at j3 similarly forces next two bits 11: w starts 10011 (the complement starts 01100). This is a finite exact first-five-symbol veto.

## 2. New: C=1 is impossible at every substitution length

By (2), C=1 needs L>=18. Since w starting with 1 must begin 10011, its first complete image sigma(1) would already contain two zeros, contradiction. Thus starts0 and w begins011. Write v=sigma(1). The word w begins sigma(0) v v, so the two consecutive v copies start at index L. Let q be the sole zero index of v, 0<=q<L.

Its initial run of q ones gives two identical factors of q−1 ones at indices L and L+1 if q>=2. By (1), q−1<=lambda(L+1); this is automatic for q<=1. The cyclic run across the v-v seam has L−1 consecutive ones starting at L+q+1. Two equal factors of length L−2 start at L+q+1, L+q+2. Thus
 L−2 <= lambda(L+q+2) <= lambda((1+lambda)L+lambda+3).
Since C=1 and A<=L, lambda<=barlambda=(L log2 3)/(L+1)−1. The RHS is increasing for lambda>=0. Let a=log2 3. Then barlambda(L+1)=(a−1)L−1, so RHS at barlambda equals barlambda(aL+2). The needed inequality would imply
 0 >= (L−2)(L+1) − ((a−1)L−1)(aL+2)
   = L[(1−a(a−1))L−(a−1)].
But 3^200<2^317 gives a<317/200, for which (a−1)/(1−a(a−1))<9, and L>=18. Contradiction. This eliminates **all C=1**, not merely a finite prefix scan.

Consequently C>=2 and L>=A>35.3, so L>=36; every primitive binary uniform fixed point or any fixed shift thereof with length <=35 is excluded.

## 3. Stronger for start-one: C>=8 and L>=142

Suppose w starts10011. The first complete image v=sigma(1) starts10011. Write its C zero positions r1=1,r2=2,...,r_C, and append the sentinel r_(C+1)=L. For two successive zero locations r_j,r_(j+1), the intervening one run of length r_(j+1)-r_j-1 gives a repeated factor of length r_(j+1)-r_j-2 starting at r_j+1 and r_j+2 (if that length is positive), so (1) requires
 r_(j+1) <= (1+lambda)(r_j+2) < (317/200)(r_j+2).
The inequality holds also for empty or singleton one runs. Iterate with integer upper bound floor(317(r_j+2)/200), starting r2=2. The maximum possible sentinel L for C=2,3,4,5,6,7 is respectively 6,12,22,38,63,103. But (2) requires A>=17.65 C and L>=A. All six inventories fail. Thus C>=8, and L>=ceil(8*17.65)=142. This is an elementary bound; it does not assert any substitution with C>=8 is realizable.

## 4. Factor complexity transfer

For any nonperiodic positive signed orbit the archived inverse occupancy identity N(X)<=p(ceil(log2(X+1))) and the new explicit height bound imply p(m)>= floor((m-log2(x_0+1))/log2(3/2)) up to at most a constant. If a density rho exists with lambda>0, p(m)/m has liminf >=1/lambda by the actual height asymptotic, not just the maximal multiplier. If lambda=0, the same inequality with arbitrary epsilon implies p(m)/m -> infinity. Thus every linear-complexity parity word forces positive exponential growth if realizable, and density >=(1+1/C0)/log2 3 when p(m)<=C0 m+O(1). This is independent of initial repetition and complements the inflating-factor test.

## Archive routes

- [AMM dyadic Sturmian phase cocycle](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/07-reflections/amm-dyadic-sturmian-phase-cocycle-repair-kps-S189.md): its scalar golden-target mismatch motivates using the actual indexed phase, not average density alone. Here the exact factor positions i,j survive substitution inflation, and slope-one languages are excluded.
- [Tournament spectral substitution law S444](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/04-computation/spectral_substitution_law_opus_S444.py): literal uniform block composition carries a marked source into full-resolution inflation. The Collatz transfer is equal **source** factors, not collapsed class spectra.
- [16-digit Collatz fork factor complexity](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/05-knowledge/results/collatz_fork_factor_complexity_20261211.md): the repeated-factor divisibility mechanism is transported from padded affine slots to every signed shortcut step. Our inequality is a full-clock analogue, not a proof of fork survival.

Principia Collatz main was checked read-only, unchanged 510467f1350a1c5076a11d21118dc9fefcee12b7. Scope: excludes specific morphic languages, does not show every orbit has such language, and makes no assertion of general periodicity or of no other cycles. The next step is to exploit the ordered gap pattern in sigma(1) when C>=2 and a zero-start source, or the larger-alphabet residue-constrained inflation theorem.
