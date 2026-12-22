# Exact multi-pressure region: Haar witness laws and suffix-minimum staircase transports

Extends [Heraclitus's sharp two-pressure envelopes](https://github.com/eliottcassidy2000/abstract-structures/blob/1db711febf816b330824ccf300ce134292079873/abstract-concepts/erdos25-haar-dependent-sharp-two-pressure-envelope.md) and [Erdős's half-pressure rigidity theorem](https://github.com/eliottcassidy2000/math/blob/42df66298cfbcc5988a32449980ea621f4235629/research/erdos25-single-thinning-annealed-joint-multiplicity-rigidity.md). This is the complete abstract ordered-coupling region for any finite collection of thinning probabilities, not yet an arithmetic construction or a proof of the half-pressure identity.

Fix a Haar cylinder B of mass m, and its witness count W with finite masses m_j and remaining mass at infinity. The possible delayed witness count V in a joint subsequential law always obeys V≥W. For a∈(0,1) let D(a)=∫_B(a^W-a^V), with a^∞=0. All results below retain the Haar marginal exactly, including its infinite atom.

## 1. The entire excess-vector feasibility law

Write F_j=μ(B,W<j)=sum_(i<j)m_i, e_0=0, e_j=ν(B,W<j≤V). Then a sequence (e_j) is realizable by an abstract ordered coupling if and only if

    0 ≤ e_j ≤ F_j,   e_(j+1) ≤ e_j + m_j     (j≥0).

Necessity uses e_j=F_j−ν(B,V<j), since V≥W. Conversely let Q_j=F_j−e_j. The displayed constraints give Q_0=0 and a nondecreasing sequence in [0,m] with limiting value ≤lim F_j. Define the finite V masses Q_(j+1)−Q_j and its infinite mass m−lim Q_j. Its CDF is at every finite threshold below the Haar CDF. The common uniform quantile coupling therefore has V≥W (normalize by m if m>0). Lifting this coupling from counts back to x∈B is done by using its conditional V-given-W kernel at each Haar address x. This changes no Haar mass or address. In particular the local constraints on e are sufficient; arbitrary independent choices 0≤e_j≤F_j would have been too permissive.

The pressure curve is exactly D(a)=(1−a)Σ_(j≥1) a^(j−1)e_j. Thus the inequalities describe the admissible entire positive-coefficient transform and all its finite projections. They do not impose arithmetic realizability of that coupling by delayed congruences.

## 2. Exact support function in arbitrary finite dimension

For d distinct bases a_i∈(0,1), the region of pressure vectors (D(a_i))_(i=1)^d is a compact convex set. Fix a real test vector λ and put f(v)=Σ_i λ_i a_i^v, f(∞)=0. Its exact support in direction λ is

    h(λ)=Σ_(j≥0) m_j [f(j)−min_(v≥j, v∈N_0∪{∞}) f(v)].

The minimum exists on the compactified count space. For every Haar atom j choose the smallest minimizing v; this simultaneously attains all pointwise bounds in the linear objective. Conversely the expectation of f(W)−f(V) gives the bound directly. Compactness follows from weak compactness of couplings with fixed W marginal and the closed order relation, and continuity of the finitely many a^W−a^V functions. Thus the intersection of all inequalities λ·D≤h(λ) is exactly the joint region; no hidden pairwise relaxation is used.

The smallest-minimizer map is nondecreasing in j: if the current suffix minimizer remains available in the next suffix, it is still the first minimizer; if it is removed, the next minimizer is larger. Moreover every nontrivial finite jump maps to a discrete local minimum of f, except that choosing infinity is always allowed. Any flat minimum is represented by its first lattice site. Let g(t)=f(t+1)−f(t), real t≥0. A nonzero sum of d distinct real exponentials has at most d−1 real zeros, counted with multiplicity, by induction: divide by one exponential, differentiate to remove its constant term, and apply Rolle. This applies to g (zero λ components merely reduce d). Negative-to-positive transitions, including across a flat stretch, therefore give at most ceil((d−1)/2) nontrivial finite local minima. Consequently a support-maximizing deterministic monotone transport rounds W up to at most ceil((d−1)/2) finite target levels, optionally to infinity, while leaving all other counts in place. At d=2 this gives exactly the single finite raise-level or high-tail jump constructions from the two-pressure theorem. At d≥3 it is an explicit multi-pressure analogue.

For numerical certification, replace all suffix values v≥K by infinity and ignore source layers j≥K. If A=max a_i and L=Σ|λ_i|, the support error is at most 2m L A^K: below K the suffix minimum changes by at most L A^K, above K the omitted contribution is bounded by 2L A^K. One backwards suffix-min scan over j=K−1,...,0 computes the finite support. This gives a uniform finite-tail certificate, not an unproven assertion of arithmetic convergence.

## 3. A literal obstruction to stitching pairwise pressure envelopes

Even with W=0 deterministically, the three bases (1/2,3/4,1/4) have the pressure triple (1/2,1/4,1/2) in EVERY pairwise projected region, but not in the joint region.

- First two are realized by V=1 deterministically.
- First and third are realized by half the mass staying at V=0 and half sent to infinity.
- Second and third are realized by V=1 with mass 1/2, V=∞ with mass 1/8, V=0 with mass 3/8. They give 1/4 and 1/2.

Yet joint realization would force V=1 almost surely from the first two pressures: let X=1−(1/2)^V. The second pressure is E[1−(1−X)^α] for α=log(3/4)/log(1/2) in (0,1). The integrand is strictly convex. Jensen gives at E X=1/2 the minimum 1/4, with equality only when X=1/2 almost surely, equivalently V=1. The third pressure must then be 3/4, not 1/2. This is a three-probe compatibility defect in the exact abstract transport model itself, before arithmetic enters.

## 4. Independent finite support check

For finite truncated Haar masses, compare explicit extreme choices with the suffix formula. The simple replay uses exact rational weights scaled to common integer denominators for the three bases above, and tests all deterministic monotone and nonmonotone choices across a few layers:

```js
let K=6,den=4**(K-1),b=[2,3,1],a=b.map(t=>Array.from({length:K+1},(_,j)=>j===K?0:t**j*4**(K-1-j)));
let m=[5,3,2],tested=0;
for(let l=-2;l<=2;l++)for(let u=-2;u<=2;u++)for(let v=-2;v<=2;v++){
 let f=a[0].map((x,i)=>l*x+u*a[1][i]+v*a[2][i]),suffix=0,sum=0;
 for(let j=K-1;j>=0;j--){suffix=Math.min(suffix,f[j]);if(j<m.length)sum+=m[j]*(f[j]-suffix)}
 let best=-Infinity;
 for(let x=0;x<=K;x++)for(let y=1;y<=K;y++)for(let z=2;z<=K;z++)
   best=Math.max(best,m[0]*(f[0]-f[x])+m[1]*(f[1]-f[y])+m[2]*(f[2]-f[z]));
 if(sum!==best)throw Error("support");tested++;
}
if(tested!==125)throw Error("test");
```
Infinity is represented by state K in this finite replay. No approximated floating comparison is used in the finite check.

## Three fresh archival transfers

- [March S39 size-weighted independence polynomial correction](https://github.com/eliottcassidy2000/math/commit/65b854904466cb70fdd9ddc4facd255f13dfd847) shows why a coarser independence polynomial loses the marked size distribution. Here the pressure curve is a transform of the full feasible excess sequence, and its coordinate margins must satisfy the exact cumulative inequalities.
- [October unit-distance polygon ladder, THM-4663](https://github.com/eliottcassidy2000/math/commit/78d53e19921b243c39ff7e6770b5d29d8c12ed41) separates spectral moment statistics from an actual three-branch pattern. Our rational pairwise-compatible triple is a literal failure of gluing lower-dimensional projections; aggregate moment tests cannot replace the joint support function.
- [December Erdős #50 quantile min-entropy surcharge](https://github.com/eliottcassidy2000/math/commit/46016d4d381c558cdf9815ebd92a27c2a23caa03) uses a coupling preserving specified marginals rather than pretending independent draws. The common-quantile construction here preserves the entire Haar marginal while realizing every admissible excess sequence, and the monotone staircase yields all exposed support directions.

The fixed-fiber ledger and peer two-pressure envelope directed the retention of the actual count layers. To prove #25, the missing step remains showing zero half-pressure defect for the arithmetic delayed progression law; the convex characterization alone cannot establish it.
