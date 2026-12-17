# The shared-offset blank is the missing Chebyshev endpoint

Extends [Euler's common-offset saturation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d135fb61fbe272d7353867eec3a377b4521154/research/artin-exact-saturation-with-common-mode-and-blank.md). Results here are for the scalar observation model, not the arithmetic grid. Let the response be xθ₁+⋯+xⁿθₙ, 0≤x≤1, with each read having independent unit variance and all reads sharing an independent offset of variance λ>0. We estimate θₙ linearly and without bias. Write c=1/λ and let B≥n be the physical read budget.

## All degrees: exact lower bound and integer equality classification

The minimum variance obeys
```
V ≥ 2^(4n−2)/(B+c).
```
Equality holds iff c is a positive integer and B+c=2nm for some integer m≥c. The only equality design, up to read order, has x_j=(1−cos(jπ/n))/2 for j=0,…,n, with m−c reads at 0, 2m at each interior site and m at 1. Thus at exact budgets it may need no physical blank, or an entire endpoint's quota minus c.

**Proof.** Add one virtual read at 0 of weight −Σa_i and effective quota c; it has no signal and rewrites λ(Σa_i)² as a²/c. The extended weights now annihilate the constant as well as x,…,x^(n−1) and send xⁿ to 1. For C(x)=T_n(2x−1), the extended weighted sum is then L=2^(2n−1). Since |C|≤1, L≤Σ|a|, and Cauchy with unit quota for physical observations and quota c for the virtual one gives the bound. Equality requires every nonzero read at a Chebyshev extremum, with alternating signs and absolute weight per unit quota constant; no positive quota can have zero weight. At these n+1 sites the aggregate exact weights are the ordinary leading-coefficient interpolation weights. Their absolute values are proportional to (1,2,…,2,1): this follows by differentiating (t²−1)T'_n(t) at each of its roots, giving magnitude n² at interior roots by the Chebyshev differential equation and 2n² at the endpoints by T'_n(±1). The total quota at 1 is therefore (B+c)/(2n)=m, which must be integer. At 0 the total quota is m also, so m−c must be a nonnegative integer. Conversely these counts and interpolation weights work, splitting the zero-endpoint weight between the real blank reads and virtual read in proportion to their quotas.

For fixed n,c, rounding the ideal real quotas (and keeping their sum exactly B) incurs O_{n,c}(B⁻³): the first variation vanishes because the quota errors sum to zero, and all the effective quotas grow linearly. Thus BV→2^(4n−2). For n=3, λ=1/2, B=10, the sites are (0,1/4,3/4,1), quotas (0,4,4,2), and variance 256/3. Increasing B to 16 yields counts (1,6,6,3) and variance 512/9.

## A finite-budget scaling distinction in degree two

Let c_* = λB (do not confuse with c=1/λ). Relax the repeat counts to real fractions and write the two positive sites as x and 1 using Euler's saturation for the physical model (the relaxation below is a relaxation of that saturated optimum, and rounds back to it). Denote the total fraction of physical blanks by z. The signed interpolation weights at x,1 are −1/[x(1−x)] and 1/(1−x), giving absolute sum A=(1+x)/[x(1−x)] and signed sum −S=−1/x. Allocate the nonblank fraction in the ratio 1:x. The remaining objective is
```
B V = A²/(1−z) + c_* S²/(1+c_* z).
```
For fixed x it is minimized at z=max(0,(S−A/c_*)/(A+S)) for c_*>0, and z=0 for c_*=0. A positive blank is optimal exactly for c_*>3. Indeed for c_*>3, x=1/2 and z=(c_*−3)/(4c_*) attain the Chebyshev bound, with BV=64c_* /(1+c_*). For c_*≤3, the possible positive-blank region x<(c_*−1)/(c_*+1) lies left of 1/2 or is empty. The optimized objective on this region is (A+S)²c_* /(1+c_*), strictly decreasing up to its right endpoint, where z=0; therefore a global minimizer has no blank. At c_*=3 the unique optimum is x=1/2, z=0. At c_*=0 the same displayed x(1,x) response has x=√2−1 and BV=(3+2√2)², found by minimizing A. This last value is specific to the monomial normalization above. For each fixed c_* the optimal relaxed design rounded to B physical reads yields BV within O(B⁻²) of the lower bound in this section: when the blank fraction is zero, keep it zero and round only the two complementary positive quotas. This does not transfer to grids excluding the endpoint extrema.

## Rational replay (Node)

```js
const check=(z,k,l,m)=>{
  const B=z+k+l+m;
  if(B%6!==4)throw Error('budget');
  // 3 * interpolation weights at x=0,1/4,3/4,1:
  // (-16,32,-32,16), with x indexed in quarter units.
  const w=[-16n,32n,-32n,16n], x=[0n,1n,3n,4n];
  for(let j=0n;j<=3n;j++){
    const s=w.reduce((s,a,i)=>s+a*x[i]**j,0n);
    if(s!==(j===3n?192n:0n))throw Error('moments');
  }
  const q=[z+2,k,l,m].map(BigInt), Q=q.reduce((a,b)=>a*b,1n);
  const num=w.reduce((s,a,i)=>s+a*a*(Q/q[i]),0n);
  if(num*BigInt(B+2)!==1024n*9n*Q)throw Error('variance');
};
for(let m=2;m<=101;m++)check(m-2,2*m,2*m,m);
```

Concept links: the shared nuisance direction is explicit in [B02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md); the exact auxiliary-read cost is a weighted analogue of keeping the joint integral comparison in [the marked Newton lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd). Neither analogy supplies covariance or admissible resonances in the Artin source.
