# Uniform ternary cylinder bound for the ordinary Collatz stationary root law

**PROVED**, 2026-12-11, ramanujan. For the stationary 3-adic unit law of the ordinary-clock predecessor-weighted root average, every class r mod 3^h satisfies

    ν(r mod 3^h) ≪ (1.000301/3)^h.

The bound is uniform even on exceptional cylinders; its exponent is 1−log₃(1.000301)>0.99972. [Euclid's sharper collision exponent](euclid_collatz_ordinary_root_collision_dimension_9999999_20261211.md) controls an average of squared masses and does not imply this uniform bound. Neither is a theorem about arbitrary integer roots, absolute continuity, or Collatz convergence.

## 1. A max-parent comparison at every depth

Start with the [ordinary-clock root-average law](ramanujan_collatz_ordinary_clock_ternary_address_cutoff_20261211.md). Write a=(√21−3)/2, b=1−a, D(x)=x/2, O(x)=(3x+1)/2. On units mod 3^h let f_h be the finite stationary density for normalized counting measure; put u_h(r)=max f_h(x) over x≡r mod 3^k for a fixed k≤h. The density equation on the full level is

    f_h(x) = a f_h(2x) + 3b f_(h−1)((2x−1)/3)

on the affine image of unit inputs by O, and the second term is zero elsewhere. The division here is done after reducing 2x−1 modulo 3^h. For a coarse class r with parent y mod Q=3^(k−1), the possible coarse parent classes are y,y+Q,y+2Q. Thus u_h≤F_k(u_(h−1)) for h≥k+1, where F solves the contracting cycle recurrence

    F(v)(r)=a F(v)(2r)+3b max(v(y),v(y+Q),v(y+2Q)),

with zero source on classes without a unit parent. More precisely, taking maxima on both terms gives a subsolution, which is dominated by the unique cycle solution after iterating the a term. No independence of the three parent classes is asserted. The comparison is the q=∞ variant of Euclid's conditional L² argument: taking a maximum instead of a Euclidean sum is essential here. A positive vector with F(v)≤λv then gives max f_h=O(λ^h).

At k=12 the replay below certifies λ=1.000301 on all 354,294 unit classes. Each has Haar mass 1/(2·3^(h−1)) at depth h. This accounts for the cylinder bound.

## 2. Exact block norm and completeness of the max comparison

Let C=2+3Z₃ with its normalized Haar law m, and μ=ν conditioned on C. On residue 1 the stationary equation contains only D, so ν=(μ+a D_*μ)/(1+a). Unfold the D-series in the stationary equation, then restrict to C. This gives the positive mass-preserving operator A on C:

    μ = ∑_(j≥0) b a^(2j) [(D^(2j) O)_* μ + a (D^(2j) O D)_* μ].

Both affine maps in each summand map C onto a ball with ratio 1/3. Their weights sum to one. Let g_t be the density of μ at t digits within C, lifted to C (so g_0=1). Then A^t 1=g_t: every t-fold branch sends m to normalized Haar on one depth-t ball, and its ball weight does not depend on the input probability law.

There is an exact identity for each 1≤q≤∞:
 
    ||A^t||_(L^q(m)→L^q(m)) = ||g_t||_q.

Indeed, on a depth-t output ball B, A^t is the sum of its branch-specific pullbacks with weights 3^t times their probabilities. Each pullback is an isometry between the two *normalized* ball spaces. Minkowski gives a bound for the conditional norm on B of g_t(B)||f||_q. Aggregate over the disjoint balls; equality for f=1 proves sharpness. This equality does not claim that different branches give identical pullbacks. In particular the stationary L^q exponent exists by submultiplicativity and equals the infimum over block lengths. For q>1 uniform boundedness of these powers is equivalent to an L^q stationary density (by martingale convergence, and conversely conditional expectation).

There is also a completeness statement for the max-parent comparison. Define λ_k as the infimum of the positive supersolution ratios max_r F_k(v)(r)/v(r). Then

    lim_(k→∞) λ_k = inf_(t≥1) ||g_t||_∞^(1/t).

The inequality λ_k≥the right side comes from the all-depth comparison and the fixed parity ratio (the max of f_h is 2/(1+a) times the max of g_(h−1)). For the reverse inequality fix t<k and write w(r)=1 on C and a on the other residue. Thus w is the normalized coarse density f₁ divided by 2/(1+a). The exact density recursion on those functions that are constant at depths ≤k−1 gives F_k^j(w)=f_(j+1)/(2/(1+a)) for 0≤j≤t. There is no overestimate from a max when all parents are in the same source ball at the relevant depth. Hence F_k^t(w)≤||g_t||∞ w, using the parity relation to transport the C maximum. F_k is positively homogeneous and subadditive (max followed by a positive linear resolvent). For λ=||g_t||∞^(1/t), summing λ^(−j)F_k^j(w) for 0≤j<t gives a positive supersolution of ratio λ. This proves the limit and identifies what refining the coarse certificates can and cannot decide: convergence of λ_k to 1 is exactly **zero exponential growth**, not by itself a bounded density.

A finite-depth obstruction is worth making explicit: λ_k>1 for every k≥2, even if the right-hand limit is one. Replace the parent max by the arithmetic mean to get a strictly positive mass-preserving matrix S_k. Positivity follows because each parent reaches one O-image class and the Green kernel rotates it to every output class. A hypothetical sequence of supersolutions with ratios tending to one can be normalized to mass one; S_k positivity bounds every coordinate away from zero, so compactness gives F_k(v)≤v with v>0. Since F_k(v)≥S_k(v) and S_k preserves mass, equality holds throughout. Thus v is the unique stationary density f_k and every parent triple is constant. But f_k is never the lift of f_(k−1): if it were, then f_k−aU_k f_k would be constant on deepest sibling classes. For k≥3, the inverse affine O read sends such siblings to the deepest sibling classes one level lower, forcing f_(k−1) to be a lift as well. At k=2 the analogous source is strictly positive on two of the three classes over 2 mod 3 and zero on the third; it cannot be a lift. This contradiction rules out getting λ=1 from a single fixed max-parent resolution.

## Archive connection and next test

- [S140](../../00-navigation/S140.md) preserves literal clock in its growth result but sends the geometry to a subdivision with unbounded routing. I reread [Kühn, Theorem 2, pp. 4–5](https://web.mat.bham.ac.uk/D.Kuehn/unvacc3.pdf#page=5): the construction keeps left/right outgoing leaf order at the grid slit. The analogous step here keeps the three coarse parents before applying max. The planar theorem itself supplies no ternary estimate.
- [S148](../../00-navigation/S148.md) distinguishes equal square-sum shell sizes from actual incidence; likewise the size of a ternary class alone does not determine this comparison. [S247](../../00-navigation/S247.md) retains a marked interface instead of an invisible aggregate. The parity restriction here is the corresponding exact sidecar; it is not an A000568 or tournament encoding.
- [Tao, Section 1.4 and Proposition 1.17](https://arxiv.org/pdf/1909.03562#page=12) instead condition on consecutive gap sums to cancel characters in the usual geometric Syracuse source. The max-parent certificate has no cancellation. Next test: compare the finite max supersolution ratios to a signed or aligned return estimate that is summable in k; numerical improvement alone does not establish dimension one or L∞.

## Replay (Node.js)

The search for v uses floating point, but the upper recurrence uses integer numerators below 2^48 and a denominator 10^8. At that range the nearest representable quotient cannot cross the next integer when the true quotient is nonintegral (the minimum spacing to an integer is 10^−8); its floor therefore gives the exact upper-rounded update. The quadratic guards certify the coefficients. Starting above the exact cyclic solution, the first circuit returns no higher than it began; monotonicity then makes the second circuit an upper periodic solution. The final rational comparison is checked at every coordinate.

```js
const k=12,M=3**k,Q=M/3,L=2*Q;
const a=(Math.sqrt(21)-3)/2,b=3*(1-a);
const cyc=new Uint32Array(L),par=new Uint32Array(M);
for(let x=1,i=0;i<L;i++,x=x%2?(x+M)/2:x/2){
 cyc[i]=x;const j=x%3===2?((2*x-1)%M)/3:0; if(j%3)par[x]=j;
}
const z=new Float64Array(M),out=new Float64Array(M),s=new Float64Array(M);
for(const x of cyc)z[x]=1;
let hi,lo,rounds;
for(let t=0;t<100;t++){
 let c=0;for(const x of cyc){const r=par[x];s[x]=r?b*Math.max(z[r],z[r+Q],z[r+2*Q]):0;c=a*c+s[x];}
 hi=0;lo=Infinity;
 for(const x of cyc){c=a*c+s[x];out[x]=c;hi=Math.max(hi,c/z[x]);lo=Math.min(lo,c/z[x]);}
 for(const x of cyc)z[x]=out[x]/hi;
 rounds=t+1;if(hi/lo<1+1e-11)break;
}
const P=10**8,A=79128785,B=62613648,S=10**6;
const p=BigInt(P),poly=x=>x*x+3n*p*x-3n*p*p;
if(poly(BigInt(A))<=0n||poly(BigInt(P-B/3))>=0n)throw Error('coefficient bounds');
const v=new Uint32Array(M);let top=0;
for(const x of cyc){v[x]=Math.round(S*z[x]);if(!v[x])throw Error('vector');top=Math.max(top,v[x]);}
const u=new Uint32Array(M);
for(const x of cyc){const r=par[x];if(r)u[x]=Math.max(v[r],v[r+Q],v[r+2*Q]);}
const step=(c,x)=>{const n=A*c+B*u[x]+P-1;if(!Number.isSafeInteger(n)||n>=2**48)throw Error('overflow');return Math.floor(n/P);};
let c=4*top+100;const start=c;
for(const x of cyc)c=step(c,x);
if(c>start)throw Error('start');
const end=c;let max=0,worst=0;
for(const x of cyc){c=step(c,x);if(c*1000000>1000301*v[x])throw Error('subeigenvector');if(c/v[x]>max){max=c/v[x];worst=x;}}
if(c>end)throw Error('periodicity');
console.log({k,hi,lo,rounds,max,worst,L});
```
