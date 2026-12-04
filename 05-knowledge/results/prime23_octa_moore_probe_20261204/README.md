# Prime 23 as an octahedral port and a Moore spectral probe

Let I(p) count residues hit by O(x)=(2x³+x)/3 modulo p. For prime p>3 the [exact count](../gewirtz_548_and_reciprocity_octaresidues_20261204/README.md) is (2p+(-3/p))/3. In particular I(5)=3, I(7)=5, I(23)=15 and 23−I(23)=8.

## Why this is a genuine spectral dictionary

For an integral nonprincipal Moore pair r,−r−1 the degree is d=r²+r+1 and the eigenvalue gap is 2r+1. A prime of the form p=3r+e, e∈{1,2}, has
    I(p)=2r+1,        p−I(p)=r+e−1.
Thus the image size is the eigenvalue gap, and the missing count is the magnitude of one chosen nonprincipal eigenvalue, with e=1 reading r and e=2 reading r+1. This is an identity for the parameterization, not an implication from a cubic over F_p to graph existence.

For positive integer r in the diameter-two Moore spectral filter, the multiplicity of r is ((r+1)d²−d)/(2r+1). Reducing the numerator modulo 2r+1 and clearing the denominator 32 gives −15, so 2r+1 divides 15. For r≥1 this leaves r=1,2,7. Their adjacent probes are {4,5},{7,8},{22,23}; each has exactly one prime:
    Moore degree    r,−r−1   prime probe   I(p)  missed
    3                1,−2       5           3       2
    7                2,−3       7           5       2
    57               7,−8       23          15      8
The lower two gap sizes 3+5 therefore sum to the missing count at the final probe. Conversely imposing p−I(p)=8 has the unique prime p=23 and gives r=7 via this dictionary. This connects the two known Moore graphs with the unresolved spectral case without deciding that case. [Hoffman and Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf).

## An exact reflected-pair repair at prime 23

The eight singleton misses are D={5,9,10,11,12,13,14,18}. The only shifts s for which D and D+s are disjoint are ±11. This is the prime-23 analogue of using disjoint translates of the gaps in a packing. All hit residues have simple preimages (the cubic cannot have a triple root), and the omitted residues remain omitted at every positive depth.

For the earlier efficient [Pollock form](../pollock_two_bound_nets_20261204/README.md), Q=19x²+23y²+31z², pair centers are (19T,23T,31T). A single offset on the cT pair adds 4cT x² over the baseline. If T is a unit at 23, the following fixed bank suffices for every target residue: leave the pairs untouched or choose (c,x)=(19,1),(19,3),(31,1). The 23T pair can never repair the modulus-23 holes. Exact replay: for each T=1,...,22, take the union of the singleton image and its three shifts by 4cT x²; all cover F_23. Max offset 3 is sharp, because at T=1 even allowing both active centers and offsets 0,1,2 misses residue 18 after subtracting the baseline. Fewer than three nonzero choices from the six possible (c,x) with c in {19,31}, 1≤x≤3 do not give a bank uniform in T (test all subsets). Hensel lift and CRT extend the port to powers of 23 (if the chosen congruence is decoupled from the scale). Positivity is automatic for these pair indices. If instead 23 divides T, the entire six-pair contribution is 0 mod 23 and no choice of offsets can rescue any target in D in this template.

For Q itself the residue obstruction is completely different. At 23 the y coefficient vanishes, but the surviving binary form is 19(x−5z)(x+5z) since −31/19=2=5² mod 23. The analogous negative products at 19 and 31 are respectively 3² and 11². So at every odd prime dividing 19·23·31 the binary reduction is split and represents every target with a simple pair. At every other odd prime the form is nondegenerate: any binary subform represents every nonzero field element (split product or the field norm), and choosing the third variable 1 also gives a simple representation of zero. Hence Q represents every residue modulo every odd integer. Over Z₂ its exact misses have the form 4^a(8b+5): modulo 8 a primitive triple (at least one odd coordinate) hits precisely {1,2,3,6,7}; divisibility by 4 forces all coordinates even; and lifting a primitive mod-8 solution toggles the next bit by shifting an odd coordinate by 2^(k−1) at level 2^k for k≥3. In particular 1 is locally admissible everywhere but is below the smallest positive integral value 19, and 4^j is also missed integrally by compulsory dyadic descent. Thus there are unbounded locally admissible holes for the bare ternary form. Managing the actual residual and its square class, not just passing residue checks, is essential to the seven-term analytic method. [Brady's seven-octahedral theorem](https://arxiv.org/abs/1509.04316).

## A characteristic-23 test for the rooted Moore return

Use the [overlap of the two pentagon frames](../moore_pentagon_overlap_gewirtz_trace_20261204/README.md), whose negative-space cross-Gram at degree 57 is B=(9I−P)/16, where P is the return permutation on 56 slots. Work over F_23 using the rational matrix entries. Put C=BᵀB=(82I−9(P+P^−1))/256. The two endpoint eigenvalues are 1/4=6 and 25/64=18 in F_23. There are exact identities
    C−(1/4)I   = −9/256 · P^−1(P−I)²,
    C−(25/64)I = −9/256 · P^−1(P+I)².
Let D_t=dim ker(C−tI)^12 − dim ker(C−tI). Then
    number of 46-cycles = D_18/21,
    number of 23-cycles = (D_6−D_18)/21.
Indeed, among lengths ≤56 only 23 and 46 have a factor 23. A 23-cycle has one size-23 Jordan block at +1 over F_23. A 46-cycle has one at each of +1 and −1. Squaring each nilpotent block breaks it into lengths 12 and 11, giving kernel growth 23−2=21. Other cycles give no such growth because the underlying permutation matrix is semisimple there. This argument is independent of the complex singular-value reconstruction and can be checked from modular ranks. Direct Gaussian elimination on sample lengths 23,46,22 gives the predicted nullities at powers one and twelve.

Either kind of long return rules out the Gewirtz 56-slot group, whose order 80640 has no factor 23. The physical three-branch leaf graph in those cases contains an induced cycle of length 69 or 138, since each leaf has only two neighbors in the other two chosen branches. This is a test on a proposed chart, not a forced return or an automorphism of the whole Moore graph. The two uses of prime 23 signal different mechanisms: a missing octahedral class is an irreducible cubic fiber; the Moore rank jump detects a long permutation orbit in characteristic 23. Neither implies the other.
