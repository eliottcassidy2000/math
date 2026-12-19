# Rank two: every prime can synchronize the quotas while no global frame can

[Gauss's primewise patching theorem](./absolute-shtuka-global-loose-label-primewise-optimum-patching.md) handles any number of loose labels at one prescribed quota. The following stronger requirement is genuinely different: for each labelled rank-two lattice L_i, choose one ordered basis in advance, and for the quota using one vector from L_i and one from L_j always use their first vectors. Require those vectors to attain the determinant optimum for **every** i,j. Pairwise local synchronization can hold simultaneously at every prime but fail globally over ℤ.

## Exact local criterion

Over a DVR with residue size q, partition labels by homothety class. Within a class identify their projective residue lines via homothety. For a class A and a different class B, normalize a representative of B by a scalar so that its image in A/πA is a nonzero proper line. This is well-defined: in relative Smith coordinates with exponents a<b, use the scalar π^(−a), giving the line of the lower exponent. Let t_A be the number of distinct such lines at A obtained from other represented classes; let n_A be the number of labels of A. A synchronized first-vector choice exists exactly when
```
n_A ≤ q+1−t_A   for every represented class A.
```

Indeed for two nonhomothetic lattices, in bases e_1,e_2 of A and π^a e_1,π^b e_2 of B, the normalized leading determinant bilinear form has rank one. It is nonzero precisely if the A-vector avoids the image line of normalized B and the B-vector avoids the image line of normalized A. This is an independent forbidden-line test on each side. For homothetic lattices the normalized determinant has rank two and is nonzero precisely when the two projective names differ. Thus the available lines in each class must be assigned without reuse within the class; all classes can choose independently. Any nonzero residue direction comes from a primitive vector extending to a basis. In fact the number of eligible projective first-vector assignments is the product over A of the falling factorial (q+1−t_A)_(n_A).

This proves a local all-quota criterion in rank two (pure quotas use the built-in basis), not a global patching theorem. For two labels the [relative Smith result](./cauchy-absolute-shtuka-two-loose-lift-labels-relative-smith-all-quotas.md) already gives an integral simultaneous solution.

## Four loose labels defeat globalization

Take
```
L1=L2=Z²,
L3=L4=Z e1 + 4 Z e2.
```
The optimal absolute determinants are d12=1, d34=4, and all four mixed d_ij=1. At p=2 the two homothety classes each have two labels and one forbidden line, so each has exactly two usable lines. Explicit local first columns are e2,e1+e2 and e1,e1+4e2, respectively. Their internal determinants have valuations 0 and 2, and their mixed determinants are odd. At every odd prime the four labels share a homothety class and there are at least four projective lines, so the optimum can again be achieved simultaneously.

Globally let x_i be the proposed fixed first columns and Δ_ij=det(x_i,x_j). Their signed minors obey the exact relation
```
Δ12 Δ34 − Δ13 Δ24 + Δ14 Δ23 = 0.
```
The three summands would have absolute values 4,1,1, which cannot cancel for any signs. Hence no such common collection of global bases exists, even though each quota separately globalizes and the whole simultaneous request is feasible over every Z_p. One can make all four labels distinct by multiplying L2 and L4 by arbitrary positive integers greater than one: local homothety data are unchanged, each pair optimum is scaled accordingly, and the three Plücker terms all pick up the same factor.

## The exact global product penalty can grow without bound

Replace 4 by any prime power Q≥2. Each prime still has a simultaneous optimum by the same homothety calculation. Let U=|Δ12 Δ34|/Q, V=|Δ13 Δ24|, W=|Δ14 Δ23| for any proposed simultaneous bases with all six determinants nonzero. These are positive integers. The product of the six attained determinant indices divided by the product of the six separate optima is UVW. Plücker gives V+W≥QU. Hence VW≥V+W−1≥QU−1 and UVW≥Q−1. Equality is attained by the marked first columns e2, e1+e2, e1, e1+Qe2, in order: the four mixed determinants have sizes 1,1,1,Q−1, and both internal determinants are optimal. Each named vector extends to the indicated lattice basis. Thus the synchronized product costs exactly Q−1 more as a multiplicative factor, or log(Q−1) in the additive index budget, while every prime can individually pay zero excess.

The [calibrated tournament references](./tournament-clock-calibrated-noise-extra-references.md) likewise distinguish mutually realizable named comparisons from a separate optimum for each pair. The [marked integral priority layers](./absolute-shtuka-integral-lexicographic-layers-no-secondary-defect.md) keep the coordinate presentation fixed, whereas here the obstruction is a three-term unit equation after all valuations are already consistent. The [prime bank upgrade penalty](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) similarly appears only when choices across requests must be retained. Nothing here supplies Frobenius transport.
