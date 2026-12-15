# Prime-power clocks reweight the concurrency ledger

The [affine fixed-translation mean](https://github.com/eliottcassidy2000/math/blob/45725f6cd1d38cdb5c58c6128ffff9ab9ca49e10/research/gilbreath-tent-mean-singular-series-line-arrangements.md) and its [mixed-weight extension](https://github.com/eliottcassidy2000/math/blob/57aaae3f4326d9bcf89df6c214407f0d9194f131/research/gilbreath-tent-mixed-singular-series-concurrency.md) extend to polynomial scale clocks, including prime roots. The new factors weight a shared collision address by its number of preimages, not by one. For prime-square clocks this can **reverse both the single-template and mixed-template orderings at infinitely many generic wheel primes**. These are results about local weights, not prime-tuple frequencies or consecutiveness.

## Exact Euler-product mean

Fix finitely many rows of offsets A_i(s)=2im+2B_i s, possibly different packet sizes k, translations m>0, and partial sums B_i for each row. Let s=P(t) for a nonconstant integer polynomial P with positive leading coefficient. Average the product of their singular series over positive t, or only over prime t in a fixed reduced progression t=b mod W; an integer progression can be used as well. Ignore the finitely many t with nonpositive scale. Then the average tends to the product over q of the expected products of the local factors
```
S_(A,q)(t) = (1 − ν_(A,q)(P(t))/q)/(1−1/q)^k .
```
At q not dividing W the expectation is uniform on F_q for integer roots, and F_q^× for prime roots; at q|W it is evaluation at b mod q. The vector of root residues is jointly uniform on the indicated product for every finite set of q; this is CRT (and the PNT in fixed progressions for prime roots).

At a generic q the finitely supported rational profile d_A(x)=k−#distinct offsets at scale x reduces with no collisions between different rational addresses, including across templates. This holds outside the divisors of finitely many nonzero denominators, numerators of address differences, and constant pair differences. Let E_q be the relevant permitted set of root residues, K=|E_q|, and
```
ρ_q(x) = #{t∈E_q : P(t)=x mod q}
D_A* = Σ_x ρ_q(x)d_A(x)
C_AB* = Σ_x ρ_q(x)d_A(x)d_B(x).
```
The local mean numerator is 1−k/q + D_A*/(qK). For a pair of templates, the mixed local numerator minus the product of the local mean numerators is
```
C_AB*/(q²K) − D_A* D_B*/(q² K²).
```
Both statements follow by adding the term d_A(P(t))/q to the generic numerator 1−k/q and expanding. For P(t)=t² and prime roots, every nonzero rational address has weight 1+χ_q(x) at generic q. Thus quadratic character data, invisible to the flat affine Gram matrix, can alter both rankings. The exceptional factors are obtained by direct finite-field evaluation.

### Interchanging the mean and Euler product

This is a concrete instance of the [Euler-product averaging problem](https://arxiv.org/abs/0805.4682). Here are sufficient estimates so that no independent-wheel assumption is needed. Every nonconstant pair difference F(t) has bounded degree and is nonzero for all sufficiently large t. Outside its finite content primes, the number of roots modulo a squarefree d is at most deg(F)^ω(d). For fixed A>0 expand (|F|/φ(|F|))^A = Σ_(d divides |F|) g_A(d); g_A is nonnegative squarefree multiplicative with g_A(q)=O_A(1/q). For d≤√T use the root count and either the ordinary class estimate or [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) for reduced classes of prime roots (if W is fixed it is included in the modulus). The latter gives O_W(T/(φ(d) log T)); non-reduced classes contain only primes dividing d, and their total weighted error is O_ε(T^ε) for arbitrarily small fixed ε. For d>√T use g_A(d)≪_ε d^(−1+ε), |F(t)|≪T^deg(F), and the divisor bound, choosing ε small enough. This bounds every fixed moment of each pair divisor weight uniformly under the relevant root average, following the [power-scale sieve argument](https://github.com/eliottcassidy2000/math/blob/5fe613474870932fcc37dcddcf233a803b2ca4e6/research/nemenyi_gilbreath_consecutive_tents_prime_and_power_scale_sieve.md). Constant nonzero differences contribute only a fixed factor. Hölder and the elementary prime-collision bound on the singular series then bound the second moment of the product and of all truncations.

Past a cutoff y containing all exceptional and small primes, the absolute tail logarithm is bounded by O(Σ_(q>y) q^−2 + Σ_(q>y dividing some F(t)) q^−1). Up to √T its mean is O(1/y) by the same residue bounds; for prime roots the non-reduced case t=q contributes O(Σ_(q≤√T)1/q / π(T;W,b))=o(1). Above √T, each polynomial difference has only O(1) such prime divisors, each with reciprocal ≤1/√T. Therefore the tail tends to zero in probability as y grows, and uniform second moments give convergence in mean. All possible zero factors are already present in the small-prime truncation. The generic local expectations are 1+O(q^−2), so their product also converges.

## Two exact reversals under prime squares

Use the [archived tent rows](https://github.com/eliottcassidy2000/math/blob/45725f6cd1d38cdb5c58c6128ffff9ab9ca49e10/research/gilbreath-tent-mean-singular-series-line-arrangements.md) with translation one.
* For the mod-five words 87 and 155, the affine totals are 79>77. At q=463 the pulled-back totals are **64<84**, so the local mean ordering is reversed. Similarly the mod-seven words 9558 and 12700 have affine totals 127<135, but at q=547 give **142>136**.
* Word 1639 has larger flat overlap with 12700 than with 9558 (276>130). At q=619 the weighted overlaps instead give **116<148**. The corresponding D* are 84, 126, 158, so even after centering, the local covariance ranking is reversed there: the difference of the centered numerators has sign of (116−148)·618−84·(126−158)<0. The same packet sizes mean the normalizing denominators are shared.

These reversals occur on infinite sets of primes, not only the tabulated q. The finite address set consists of nonzero rationals. For a nonzero rational a/b, χ_q(a/b)=χ_q(ab), so each sign is constant in a fixed reduced residue class modulo 8 times the product of the odd prime divisors of the finitely many ab. The sample primes are coprime to that modulus. Quadratic reciprocity and Dirichlet give unbounded q with exactly the same pulled-back ledgers. Discard the finite exceptional set. For the centered comparison the negative linear coefficient dominates the fixed correction. No global comparison of the infinite products, and no asymptotic for actual primes in the tent, is inferred.

```js

const z={
87:[0,0,1,3,6,2,7,2,6,3,1,0,0],155:[0,0,1,3,0,4,9,4,0,3,1,0,0],
9558:[1,1,0,2,5,1,6,0,7,0,6,1,5,2,0,1,1],1639:[3,3,4,6,9,5,0,6,13,6,0,5,9,6,4,3,3],
12700:[4,4,3,1,4,8,13,7,0,7,13,8,4,1,3,4,4]};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const frac=(a,b)=>{if(b<0){a=-a;b=-b;}const d=gcd(a,b);return [a/d,b/d].join("/");};
const sums={};const prof={};
for(const [w,h] of Object.entries(z)){
 const B=[0];h.forEach(v=>B.push(v+B.at(-1)));sums[w]=B;
 let P={};for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(B[j]!==B[i]){
  const key=frac(i-j,B[j]-B[i]); if(key in P)continue;const [a,b]=key.split("/").map(Number);
  P[key]=B.length-new Set(B.map((x,l)=>l*b+x*a)).size;
 }prof[w]=P;
}
const mod=(x,q)=>(x%q+q)%q;
function profile(q,U,unit){
 const vals={};for(const w of U){
  const P=prof[w], E={}, seen=new Set();for(const [key,d] of Object.entries(P)){
   const [a,b]=key.split("/").map(Number);let r=0;if(!mod(b,q))return null;
   while(mod(b*r-a,q))r++;if(seen.has(r))return null;seen.add(r);E[r]=d;
  }vals[w]=E;
 }
 const pair=[...new Set(U.flatMap(w=>Object.keys(prof[w])))];
 const seen=new Set();for(const key of pair){const [a,b]=key.split("/").map(Number);let r=0;while(mod(b*r-a,q))r++;if(seen.has(r))return null;seen.add(r);}
 const out={},C=[];for(const w of U)out[w]=0;
 for(let i=0;i<U.length;i++)C.push(Array(U.length).fill(0));
 for(let t=unit?1:0;t<q;t++){
  const r=t*t%q,a=U.map(w=>vals[w][r]??0);
  for(let i=0;i<U.length;i++){
   if(a[i]!==sums[U[i]].length-new Set(sums[U[i]].map((v,j)=>mod(j+v*r,q))).size)throw Error("reduction");
   out[U[i]]+=a[i];for(let j=0;j<U.length;j++)C[i][j]+=a[i]*a[j];
  }
 }
 return {q,unit,D:out,C};
}

const U=["1639","12700","9558","87","155"];
for(const q of [463,547,619]){
 const a=profile(q,U,true);if(!a)throw Error("not generic");
 const qdata=[a.D["87"],a.D["155"],a.D["9558"],a.D["12700"],a.C[0][1],a.C[0][2]];
 if(JSON.stringify(qdata)!==JSON.stringify(({463:[64,84,150,164,444,228],547:[104,76,142,136,288,172],619:[102,94,158,126,116,148]})[q]))throw Error("census");
}
for(const addresses of Object.values(prof))for(const key of Object.keys(addresses)){
 const [a,b]=key.split("/").map(Number);if([463,547,619].some(q=>!mod(a*b,q)))throw Error("nonunit squareclass address");
}
```
