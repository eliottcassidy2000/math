# Shared exact notches: harmonic combs and close pairs

Euler's [named-gap clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b31cd2e54a7814ea61f7b1dcd99baa78d89357c6/sources/split-witt-artin-exact-grid-root-budget.md) buys one positive factor per notch, with a sharp additive span for colliding copies. Distinct structured notches can instead share support. Two sharp joint costs and one physical-grid rigidity statement make that distinction exact.

In this note a clock is a positive probability law μ in one interval, and a notch at v means its Fourier transform F(v)=∫exp(ivt)dμ(t) vanishes. Span is the length of an interval supporting the law, invariant under translating it. No signed Artin weights are assumed known.

## The first m harmonics fit in one almost-full turn

For the named gaps v,2v,…,mv with v>0, the exact minimum **one-port** span is

    2πm/[(m+1)v],

attained uniquely up to translation by the equally weighted m+1 successive roots-of-unity phases, spaced 2π/[(m+1)v]. In particular the independent-notch cost π(1+1/2+…+1/m)/v can be replaced by a cost uniformly below 2π/v. This is a different regime from m copies of the same notch, which require the confluent derivatives and span mπ/v.

Proof. Center a candidate shorter arc at zero and use phase θ=vt, so |θ|≤Lv/2≤π. The first m zero moments prescribe all integrals of trigonometric polynomials of degree ≤m exactly as uniform circle measure. For P(z)=sum_{j=0}^{m−1} c_j z^j, positivity on this arc gives
```
    cos(Lv/2) · sum_j |c_j|²
      ≤ integral cos(θ) |P(exp(iθ))|² dμ
      = Re sum_{j=0}^{m−2} c_j conjugate(c_(j+1)).
```
The minimum Rayleigh quotient of the tridiagonal matrix with adjacent entries 1/2 is −cos(π/(m+1)), by its sine eigenvectors. So L≥2πm/[(m+1)v]. Equally spaced roots give equality. At equality the optimizing sine polynomial forces every mass point to be an endpoint or one of its at most m−1 zeros, since the nonnegative integrand after subtraction integrates to zero. There must be at least m+1 mass points, because the functions 1,z,…,z^m are orthonormal. The explicit roots already fill all possible support points, and their weights are determined uniquely by the Vandermonde matrix.

On an arbitrary fine time mesh h, the same notches can be made **exactly**, with positive weights and span at most the optimum plus 4h, once vh is sufficiently small for the fixed m. In phase units ε=vh, bracket each root θ_j by grid phases at signed distances −α_j and +β_j with α_j,β_j∈[ε,2ε]. Put v(θ)=(1,cosθ,sinθ,…,cos mθ,sin mθ). Parametrize the two nearby weights by their total and their signed first displacement. The resulting two columns of the moment system are respectively the interpolation at θ_j (v(θ_j)+O_m(ε²)) and the difference quotient (v′(θ_j)+O_m(ε)). The limiting matrix [v(θ_j),v′(θ_j)] has full row rank: a row relation would give a trigonometric polynomial of degree m with a double zero at each of m+1 distinct points, impossible unless identically zero. Starting from total weights 1/(m+1) and zero displacements gives residual O_m(ε²). Solve with a uniformly bounded right inverse, so the total and displacement corrections are O_m(ε²). Converting displaced totals back to the two grid weights divides by a quantity ≥2ε, making O_m(ε) corrections to a positive split bounded away from zero at fixed m. The first and last bracket add at most 4ε in span; translating by a mesh multiple places the clock in nonnegative time.

## Two close named gaps have a sharp common cost

For 0<v<w≤3v the exact minimum one-port span for **both** F(v)=F(w)=0 is

    4π/(v+w).

Center and symmetrize the clock; both notch conditions survive. Put u*=2π/(v+w). For 0<u<u*, the difference
`cos(vu)−cos(wu)=2 sin((w+v)u/2) sin((w−v)u/2)`
is strictly positive. Thus a symmetric clock of half-span <u* that integrates both cosines to zero would have to sit entirely at u=0, which does not give a notch. At u* the two cosines agree at c≤0 because v u*∈[π/2,π); mix radius 0 and radius u*, with mass 1/(1−c) at the latter and split it evenly between its two signs. Both notch integrals then vanish. The save over buying independent notches is π(w−v)²/[vw(v+w)], while at collision w→v the span tends to the double-notch price 2π/v. The bound is not extended to w>3v here.

## When a correlated clock does not save time

For a spectrum of m+1 consecutive harmonics, use the **commensurate** grid h=2π/[(m+1)v], and ask a positive joint law (X,Y) to annihilate all nonconstant cubic triples. All pairs of residues (r,s) mod m+1 occur among the tested differences: take the top harmonic γ=mv, and vary the other two frequencies so γ−η=rv, γ−κ=sv with 0≤r,s≤m. All nontrivial joint Fourier coefficients on (Z/(m+1))² are therefore zero. The pushed-forward joint distribution is necessarily uniform on **every** residue pair. In particular the pair (m,m) must appear, with X+Y≥2mh when both physical times are nonnegative. This proves the optimum correlated total span on this grid equals the independent optimum 2mh. Correlation is not universally free just because all three ports use one comparison.

For m=1 the same correlated lower bound holds *off the grid*. Indeed, rescale by v and write x,y≥0 with x+y<2π. The imaginary parts of the three notch conditions give
`E[sin x+sin y−sin(x+y)]=0`.
The integrand equals 4 sin(x/2)sin(y/2)sin((x+y)/2), positive whenever both times are positive. So the law must live on the two axes. There cos x+cos y=1+cos(x+y), contradicting the three real notch conditions. The independent equal steps on {0,π/v} attain total span 2π/v. For m>1 the continuum correlated optimum is not asserted.

## Archive transfers

- [Fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md): keep the precise relation between named frequency gaps before budgeting them. The harmonic progression uses one finite quadrature, while the confluent case keeps jets and incurs additive span.
- [Reciprocal exterior budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md): a certificate in a common marked frame prices a span. Here the tridiagonal quadratic form and the positivity of the interval determine the exact same threshold.
- [Coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md): simultaneous notches can close with cheaper one-port transport, but the joint cube still requires every shared residue pair on the commensurate grid. Local coherence does not reduce that joint footprint.

The replay checks explicit notches and the eigenvector used in the lower bound.

```js
const z=(t)=>[Math.cos(t),Math.sin(t)], norm=Math.hypot;
function fourier(L,v){
 let a=0,b=0;for(const [x,w] of L){const [c,s]=z(v*x);a+=w*c;b+=w*s;}return norm(a,b);
}
for(let m=1;m<=12;m++){
 const rows=Array.from({length:m+1},(_,j)=>[2*Math.PI*j/(m+1),1/(m+1)]);
 for(let k=1;k<=m;k++)if(fourier(rows,k)>1e-11)throw Error(m);
 // Eigenvector of the m-by-m half-adjacency tridiagonal used in the lower bound.
 const q=Array.from({length:m},(_,j)=>(j%2?-1:1)*Math.sin((j+1)*Math.PI/(m+1)));
 for(let j=0;j<m;j++)if(Math.abs(((q[j-1]||0)+(q[j+1]||0))/2+Math.cos(Math.PI/(m+1))*q[j])>1e-11)throw Error('Jacobi');
}
for(const r of [1.001,1.2,1.5,2,2.9,3]){
 const a=2*Math.PI/(1+r),c=Math.min(0,Math.cos(a)),p=1/(1-c);
 const L=[[0,1-p],[-a,p/2],[a,p/2]];
 if(fourier(L,1)>1e-11||fourier(L,r)>1e-11)throw Error(r);
}
console.log({harmonicDegrees:[1,12],closeGapRatios:[1.001,1.2,1.5,2,2.9,3]});
```

This is a positive-clock design after signed spectral issues have been separated, not a proof of Artin holomorphy.
