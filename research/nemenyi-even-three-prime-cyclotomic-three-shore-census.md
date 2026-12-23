# Even three-prime clock: complete binary primitive-harmonic census

The [two-prime row/column dictionary](https://github.com/eliottcassidy2000/math/commit/4f35cd3302d4f30b0ae69eb1d3b361acb01ad068) has a particularly transparent three-prime extension when one prime is 2. Let q,r distinct odd primes. Identify the clock of order 2qr with a pair of q×r binary sheets A0,A1 via CRT. Blindness of the primitive harmonic means that the difference D=A0−A1 is an additive integer matrix with entries in {−1,0,1}, since the 2-root is −1 and the q,r-root sum of D must vanish. The preceding additive matrix criterion applies.

All solutions are classified as follows.

1. Row stripe: D depends only on row (each row marked −1,0,+1).
2. Column stripe: similarly.
3. Genuine mixed: D=−1+1_R(i)+1_C(j) for unique nonempty proper subsets R of q rows, C of r columns.

Proof of exhaustiveness: mixed differences vanish, so D=u_i+v_j; choose integer u,v by subtracting one reference row/column. If both vary, their positive integer spreads sum to at most two, hence both spreads equal one, and minimum is −1, maximum +1. This is exactly the listed mixed chart. Conversely every chart has zero primitive readout. Above D=+1 the sheet pair is uniquely (1,0), above D=−1 uniquely (0,1), and each zero freely chooses (0,0) or (1,1).

Consequently the exact number of binary masks with a blind primitive first harmonic is

B(q,r)=(2+2^r)^q+(2+2^q)^r−(2+2^(qr))
       +Σ_{a=1}^{q−1}Σ_{b=1}^{r−1} binom(q,a)binom(r,b)2^[a(r−b)+(q−a)b].

For the stripe counts use the zero-sheet freedom row by row or column by column, subtract the three constant differences counted twice, and then count mixed charts. All zero cells retain an independent binary copy, unlike the two-prime situation.

**No coordinate prime-cycle masks.** A 2-cycle is precisely a D=0 cell with both sheets occupied; excluding such cycles forces both entries zero on D=0. If D is a stripe and nonzero, its full row or column lies in one sheet and gives a q- or r-cycle. In a mixed chart with zeros empty, support consists of two opposite rectangles on opposite sheets, neither containing a full coordinate line because both subset cuts are proper. Thus the exact number of nonempty cycle-free vanishing masks is (2^q−2)(2^r−2); the weight distribution is the sum of binom(q,a)binom(r,b) at weight ab+(q−a)(r−b). Minimum weight is q+r−2, by bilinear minimization on 1≤a≤q−1, 1≤b≤r−1, attained at the two opposite corners; exactly 2qr masks attain it. For q=3,r=5, the first noncycle structure at clock30 has weight6 and 30 minimal masks. This agrees with known nontrivial vanishing-sum lower-bound phenomena, but the full simple two-sheet census provides an explicit combinatorial description.

For N=2^a q^b r^c, a,b,c≥1, field-degree slicing at D0=N/(2qr) makes each of the D0 CRT fibers independent, as in the two-prime proof. Total blind binary masks B(q,r)^D0; those with no coordinate prime-cycle in any fiber are (1+(2^q−2)(2^r−2))^D0, including the empty mask. The smallest nonempty one still has weight q+r−2.

Roots: mixed 3+1 tetrahedral completion, 30 and 6 in the prior Collatz/Zsigmondy clocks, and two-copy tournament matrix tiling. This new three-shore mask structure goes beyond the peer capped Fourier-hole model but does not assert actual prime harmonic constraints.
