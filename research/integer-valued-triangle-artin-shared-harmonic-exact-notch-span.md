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

## Minimal-atom correlated clocks for every even harmonic order

The [seven-atom three-tone clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/de011ed72253e4d547a4829592e18ba7c3487ddb/sources/artin-three-harmonics-seven-atom-cyclic-clock.md) extends to every spectrum {0,v,…,2rv}. Put M=3r²+3r+1. There is an exact **M-atom** correlated clock, and no positive clock at any horizon can use fewer atoms. The best translate of the specific cyclic subgroup below has total horizon

    (2π/v) · (2(M−1)−3r)/M,

strictly below the independent exact horizon (2π/v)·4r/(2r+1). For r=1 the formula gives 18π/(7v); for r=2 it gives 60π/(19v) with 19 atoms.

Let H_r comprise the lattice pairs (a,b) with max(|a|,|b|,|a−b|)≤r. The required frequency-difference pairs are exactly H_(2r) minus zero: a,b are realized as γ−η,γ−κ in units v iff the spread of {0,a,b} is at most 2r. Characters indexed by H_r therefore have pairwise inner product zero as functions on any exact clock. There are M such characters and they have norm one, proving the atom lower bound.

The integer map f(a,b)=(2r+1)a−r b modulo M is injective on H_r. For a difference in H_(2r) set b′=−b. Then |a|,|b′|,|a+b′|≤2r and |(2r+1)a+r b′|≤(2r+1)2r<2M. If the value is 0, coprimality forces a multiple of r and b′ the matching multiple of 2r+1, impossible nontrivially inside the hexagon. If it is M, write a=1+r k by reduction modulo r, so b′=3r+1−(2r+1)k. For k≤0, b′>2r; for k=1, a+b′=2r+1; for k≥2, a>2r. The negative case is its reflection. Thus uniform mass on the grid subgroup generated by ((2r+1),−r), with mesh 2π/(Mv), makes every required nonzero character vanish. Translating either coordinate preserves the zeros.

For the sharp translated horizon of this particular subgroup, its cosets are represented by r x+(2r+1)y=c modulo M on integer representatives 0≤x,y≤M−1. On replacing x,y by deficits u=M−1−x, w=M−1−y, minimizing horizon means maximizing over c′ the shortest cost u+w of a nonnegative representative satisfying r u+(2r+1)w=c′. The three allowable reductions are subtract (2r+1,−r) when u≥2r+1, subtract (−r−1,2r+1) when w≥2r+1, and subtract (r,r+1) when both u≥r and w≥r+1. All preserve the residue, stay nonnegative, and strictly decrease cost. They terminate in
```
    0≤u,w≤2r, excluding the corner u≥r, w≥r+1.
```
That domain has exactly M points and represents all residues (r alone is coprime to M). Consequently every point in it is the unique reduced representative and is shortest by the decreasing reductions. Its maximal cost is 3r at (2r,r). This proves the claimed horizon within the translated subgroup. Fractional grid translations merely add the two nonnegative fractional offsets to the least representatives, so cannot improve it. The strict saving over independent clocks, in units 2π/v, is r/[M(2r+1)]. No continuum optimal-horizon claim is made at r≥1 beyond this subgroup.

The hexagonal aperture is the actual graph-geometric content: the named spectrum sees all character differences in one radius-two hexagon, while the sharp atom count is the radius-one half of that diameter. The L-shaped residue representatives answer a different question, the time horizon of that finite carrier.

```js
for(let r=1;r<=24;r++){
 const M=3*r*r+3*r+1,mod=x=>((x%M)+M)%M;
 const seen=new Set;
 for(let a=-r;a<=r;a++)for(let b=-r;b<=r;b++)if(Math.abs(a-b)<=r)
  seen.add(mod((2*r+1)*a-r*b));
 if(seen.size!==M)throw Error('hex');
 const dist=new Int32Array(M).fill(-1),todo=[0];dist[0]=0;
 for(const u of todo)for(const a of [r,2*r+1]){
  const v=(u+a)%M;if(dist[v]===-1){dist[v]=dist[u]+1;todo.push(v);}
 }
 const hard=mod(r*r-2*r-1),c=mod((3*r+1)*(M-1)-hard);
 let horizon=0;
 for(let x=0;x<M;x++)for(let y=0;y<M;y++)if(mod(r*x+(2*r+1)*y)===c)horizon=Math.max(horizon,x+y);
 if(Math.max(...dist)!==3*r||dist[hard]!==3*r||horizon!==2*(M-1)-3*r)throw Error('horizon');
}
console.log('24 hexagonal radii and optimal translated clock horizons');
```

## Odd harmonic orders: the matching atom count as well

For an odd maximum gap index m=2k−1, the exact minimal number of atoms on any horizon is **3k²**. The orthogonality set is the anticode
`0≤a,b≤2k−1, 1−k≤a−b≤k`.
It has hexagonal diameter 2k−1 and cardinal 4k²−[(k−1)k/2+k(k+1)/2]=3k², so its named characters must again be orthonormal.

Construct an exact clock on the mesh 2π/(3kv) by choosing i,j∈{0,…,k−1}, h∈{0,1,2} uniformly and using grid coordinates
`x=3i+h, y=3j+((h+1) mod 3)`.
A character indexed by (a,b) first vanishes on one of the k-grids unless both indices are multiples of k. If they are, divide by k. A nonzero difference in the required hexagon then reduces to a nonzero member of H_1, whose coordinate sum is nonzero modulo 3. The last three-way choice cancels it. Thus this is a minimum-atom clock. Its horizon is (2π/v)(2−1/k), the independent time optimum (though achieved with fewer atoms for k>1). Within this subgroup's translates the different choices of the relative residue are 0,±1 modulo 3; the latter minimize the largest residue sum at 3, while 0 gives 4, so the stated translated horizon is exact for this subgroup, not an unrestricted optimum.

For m=2 the seven-atom result has since been strengthened by the [full seven-atom continuous rigidity argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/081188d50b8f0e2c6b8f8d6c755b802cfc9b815c/sources/artin-three-harmonics-seven-atom-rigidity.md); shorter clocks with additional atoms can and do exist. The generalized lower bounds here are **about atom count**, not claims that minimizing atom count always minimizes horizon.

```js
for(let k=1;k<=10;k++){
 const m=2*k-1, q=3*k, angles=[];
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)for(let h=0;h<3;h++)angles.push([3*i+h,3*j+(h+1)%3]);
 let count=0;for(let a=0;a<=m;a++)for(let b=0;b<=m;b++)if(a-b>=1-k&&a-b<=k)count++;
 if(count!==angles.length||Math.max(...angles.map(([x,y])=>x+y))!==6*k-3)throw Error('odd size');
 for(let a=-m;a<=m;a++)for(let b=-m;b<=m;b++)if((a||b)&&Math.abs(a-b)<=m){
  let x=0,y=0;for(const [s,t] of angles){const u=2*Math.PI*((a*s+b*t)%q)/q;x+=Math.cos(u);y+=Math.sin(u);}
  if(Math.hypot(x,y)>1e-8)throw Error([a,b,k]);
 }
}
console.log('10 odd harmonic anticode sizes and grid laws');
```
