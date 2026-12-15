# Sharp partial-power losses on a marked Witt graph

[Cauchy's full-power law](https://github.com/eliottcassidy2000/math/blob/e51aafe6c4d40e2d0648fb74987fe0dcde32932c/research/project11-witt-degree-d-core-smith-full-mark-test.md) forces d-fold Smith blocks if all powers are marked. Here one can quantify the exact deterioration when only a short initial segment of powers is read. This is one fixed unramified two-axis graph, not an identification of arbitrary vector packets.

Let R be an unramified Witt DVR, S/R its unramified degree-d extension, and θ a residue-field generator. Use the marked R-direct summand B=graph(F) in S⊕S, for an R-linear F:S→S. Multiplying by θ^j and reducing modulo B identifies its test with the commutator [F,θ^j] up to sign. Let T_t stack the first t tests, 1≤t≤d−1.

**Results.**
1. If T_t is not zero, its least finite Smith exponent occurs at least **t+1 times**. This bound is sharp at any prescribed finite valuation. Thus d-fold leading stability needs all d−1 powers, even on two-axis graph packets.
2. For **one** power the full profile is classified: either all exponents are infinite, or the smallest finite exponent occurs at least twice. Every such profile of length d can be realized, with arbitrary higher exponents (finite or infinite). For degree three, (1,1,4) is allowed, whereas (1,4,4) is not.

## One commutator misses exactly the identity Frobenius channel

Write σ for residue Frobenius lifted over R. The d functions σ^j form an S-basis of End_R(S): over the residue field this is the linearized-polynomial independence bound (degree below q^d), and Nakayama gives the integral statement. Write F=Σ a_j σ^j. The commutator C=[F,θ] has coefficients a_j(σ^jθ−θ). The j=0 term vanishes, and all j≠0 multipliers are units. Therefore the possible C are exactly the endomorphisms whose identity Frobenius coefficient is zero.

A nonzero rank-one residue endomorphism has shape u·Tr(vx) for nonzero u,v. Its identity Frobenius coefficient is uv≠0, so C divided by its smallest uniformizer power cannot have rank one mod p. Conversely every residue rank r≥2 is possible with identity term zero: choose any K-subspace U of dimension d−r, take its monic linearized subspace polynomial L_U with zero set U, and compose L_U with σ. All its Frobenius indices are then 1,…,d−r+1⊆{1,…,d−1}, and its rank is r. The polynomial L_U can be constructed by adjoining one basis vector at a time and replacing L(x) by L(x)^q−L(v)^(q−1)L(x); this preserves exact roots and the monic leading term.

To realize a prescribed full one-power profile, subtract its minimum ν from all finite exponents and first construct a residue zero-identity term endomorphism of rank r equal to the number of zero offsets, r≥2. Decompose it into r rank-one trace maps with independent output vectors u_i and independent input trace vectors v_i. Lift and extend both to R-bases of S. Form the weighted sum p^(offset_i) u_i Tr(v_i x), with infinity weight zero. Its identity coefficient is divisible by p by the chosen residue construction. Adjust one v_i of zero offset by subtracting that unwanted coefficient divided by u_i. The adjustment lies in pS, so the basis and desired Smith profile stay intact; the coefficient becomes exactly zero. Multiply by p^ν and recover F by dividing the other Frobenius coefficients by their units. This proves both sides of the classification.

## Consecutive powers shrink the kernel one dimension at a time

For any x, [F,θ^j](x) is Σ_(0≤i<j) θ^(j−1−i) C(θ^i x). The common kernel of the first t commutators, after dividing out their least valuation and reducing mod p, is therefore exactly
```
K_t = ∩_(0≤i<t) θ^(−i) K_1,
K_1 = ker(C mod p).
```
The least valuation of the stack is that of C itself, because C is included and every other term is obtained integrally from it. As long as K_t is nonzero, equality K_(t+1)=K_t would imply θ-invariance, making it all of the scalar field by irreducibility. That contradicts nonzero C. Since the first kernel has codimension at least two, the stack has rank at least t+1, counting the leading Smith factors.

Sharpness: in the rank-two construction choose U=span_K(1,θ,…,θ^(d−3)). Then K_t contains the span of 1 through θ^(d−t−2) when this range is nonempty, giving dimension exactly d−t−1 by the upper bound. Lift the endomorphism in the zero-identity Frobenius channels and scale it by any p^ν. Thus each partial mark level t has its own exact leading price, not merely “full or incomplete.”

[Replay](https://github.com/eliottcassidy2000/math/blob/230c80043887eed4876d3456afc1d826a6a8f418/04-computation/project11-witt-graph-partial-power-rank.js) verifies every available first-commutator rank and the sharp stack ranks 2,3,…,d in binary degrees two through eight. The classification only describes a common named unramified graph at one prime; it does not produce a common low-height lift across primes.
