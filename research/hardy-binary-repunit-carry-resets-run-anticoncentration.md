# Cyclic carry resets price every binary repunit residue by its run count

Let q=2^L−1, and choose a nonzero canonical residue a, 0<a<q, with r cyclic one-runs and r zero-runs. Write ℓ₁,…,ℓ_(2r) for their lengths. Let N_W(a) count pairs of L-bit words totaling W ones whose sum is a mod q. These are integer multiplicities, not a prime count.

**Uniform bound.** At every W, N_W(a) is O(2^L/sqrt(r)), with an absolute constant. This order is attained for alternating a and W=L by [Riemann's alternating calculation](https://github.com/eliottcassidy2000/math/blob/f268e3efcc866ecbf454353a1e9fa070a11e6da0/research/riemann-repunit-two-block-central-mass-run-versus-alternation.md). Equivalently, compared with the central average multiplicity, an individual residue with Θ(L) runs has no growing concentration factor.

**Long-run law.** At the central histogram the exact error bound is
```
|2^(−L) N_L(a) − ρ_r| ≤ Σ_i 2^(−ℓ_i) + 2^(−L),
ρ_r = 3^(1−2r) Σ_(j=0)^(r−1) binom(r−1,j)^2 4^(r−1−j).
```
For fixed r and all runs long, the limiting constants start 1/3, 5/27, 11/81. If r grows and Σ_i 2^(−ℓ_i)=o(r^(−1/2)), the central count is asymptotic to 2^L/sqrt(8πr). The alternating residue has the same scale with a factor sqrt(3) larger than this long-run constant. None of these statements claims the global maximizer among all nonzero residues.

## Exact cyclic reset model

Use the two-state carry transfer from the source above. At z=1 the matrices normalized by 2 are stochastic: at digit 0, keep the carry with probability one half or reset it to 1; at digit 1, keep it or reset it to 0. Distinct actions that give the same output state are still two separate choices. A mask of reset decisions with a reset anywhere gives **one** cyclic carry path, determined by the most recent reset. The all-keep mask gives both constant paths, neither at W=L for a nonzero canonical residue. This is an exact representation of normalized counts, including the endpoint correction at other W.

For the central weight the number of next carries equal to 1 must be L−wt(a): indeed the sum of column digits is wt(a)+Σ e_i by telescoping. For masks with a reset in every run, entry to a run is at the previous run's opposite target. Therefore, comparing with the baseline of one carry at each zero digit, the discrepancy in each run is the number of keep decisions before the first reset, with alternating signs. Extend the finite run decisions by fresh independent coins to get independent geometric variables G_i with Pr(G_i=k)=2^(−k−1). Unless some run has no reset, the whole discrepancy is Σ_(odd i)G_i−Σ_(even i)G_i, up to an overall sign. The total failure probability is at most Σ2^(−ℓ_i). Adding the possible extra all-keep path costs at most 2^−L. The probability of a tie between two independent sums of r such geometrics is ρ_r, by squaring the negative binomial mass. Summing the series ∑ binom(k+r−1,r−1)^2 x^k at x=1/4 gives the displayed finite polynomial (or apply the elementary transformation of the binomial-square generating function). Finally its integral is the central coefficient of (5−4cos θ)^−r. The unique maximum is at zero, where log(5−4cos θ)=2θ²+O(θ⁴); the Gaussian integral gives 1/sqrt(8πr).

## Uniform Fourier bound from short carry motifs

Put T_i=M_i(z)/2 for |z|=1. Each absolute row sum is at most 1. Starting in carry state 0, the two-symbol block 01 has first-column entry (2+z)/4, while 00 has second-column entry (z+2z²)/4. In either case that entry merges positive path weights 1/2 and 1/4 with phase ratio z. Its deficit from the unweighted path mass is
```
(3−|2+z|)/4 = (1−cos θ)/(3+|2+z|) ≥ (1−cos θ)/6.
```
Prepending 1 gives both start states at least one half of their path mass in state 0 after that first symbol, so either motif 101 or 100 contracts the absolute row-sum norm by at least (1−cos θ)/12. This works even when a run is arbitrarily long; it uses just the first one or two zeros.

For every cyclic zero-run take the motif consisting of its preceding 1 and either its first two zeros, or its sole 0 and the next 1. Only neighboring motifs may overlap. By skipping alternate runs and, on an odd cycle, skipping the last overlap, at least floor(r/2) motifs are disjoint. Rotate the trace to avoid splitting a chosen motif at the boundary. Its absolute value is at most 2 exp(−floor(r/2)(1−cos θ)/12). Coefficient inversion gives O(1/sqrt(r)) uniformly in the requested carry count (take the trivial bound at r=1). This is a cyclic, full-apex pointwise statement; [Hardy's collision bound](https://github.com/eliottcassidy2000/math/blob/d3db70c60904a2ccc24fb3f164358ad67b34bd77/research/hardy-mersenne-two-balanced-blocks-total-variation.md) is the complementary average statement. For related noncyclic and cyclic digit-addition methods see [Spiegelhofer–Wallner on binary digit addition](https://arxiv.org/abs/2005.07167) and [their Tu–Deng work](https://arxiv.org/abs/1707.07945); neither is assumed as an extremizer result here.

## Archive inputs

- [March Pfaffian–path trace comparison](https://github.com/eliottcassidy2000/math/blob/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918/04-computation/pfaffian_path_duality.py) suggested keeping the cyclic trace rather than a fixed-start entry. Here closing the trace accounts for the extra all-keep path. It does not identify the transfer with a tournament determinant.
- [July geometric-weight two-slot dichotomy](https://github.com/eliottcassidy2000/math/blob/867d5ece7a20dc68a15722d2c77bda5fdbc9bf1c/01-canon/theorems/THM-3022-two-slot-moment-dichotomy-for-weight-sequences.md) suggested looking for a memoryless waiting time. Here it comes from an explicit reset coin, not a factorial functional.
- [November clock-boundary simulation](https://github.com/eliottcassidy2000/math/blob/ec612b13140bfccdb6a74729dd6f6b4189fcd66f/05-knowledge/results/clock_boundary_simulation_20261103/README.md) keeps logically closed states distinct from physical histories. The all-keep decision word similarly has two cyclic lifts, while every other reset word has one. No physical-clock theorem is used.
- The [repunit carry-poset atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/088faee47dfaab747488aa81f6d72ba9436bbcc3/abstract-concepts/repunit-carry-poset-exact-digit-sum-spectrum.md) distinguishes support from multiplicity. The reset model refines the latter without inserting prime weights.

## Exact replay

```js
function count(a,L){
 const sig=Array.from({length:L},(_,i)=>(a>>i)&1),w=L-sig.reduce((a,b)=>a+b,0);
 let out=0;
 for(let b=0;b<2;b++){
  let X=new Int32Array(w+1),Y=X.slice();
  (b?Y:X)[0]=1;
  for(const bit of sig){
   const A=new Int32Array(w+1),B=A.slice();
   for(let t=0;t<=w;t++){
    A[t]=bit?2*X[t]+Y[t]:X[t];
    if(t)B[t]=bit?Y[t-1]:X[t-1]+2*Y[t-1];
   }
   X=A;Y=B;
  }out+=(b?Y:X)[w];
 }
 return out;
}
function cyc(a,L){let t=0;for(let i=0;i<L;i++)t+=((a>>i)^(a>>((i+1)%L)))&1;return t/2;}
function runs(a,L){
 const x=Array.from({length:L},(_,i)=>(a>>i)&1);
 let s=x.findIndex((v,i)=>v!==x[(i+L-1)%L]);const out=[];
 for(let i=0;i<L;){const bit=x[(s+i)%L];let j=i+1;while(j<L&&x[(s+j)%L]===bit)j++;out.push(j-i);i=j;}
 return out;
}
function central(a,L){const full=(1<<L)-1;let picked=0,N=0;
 for(let R=1;R<=full;R++){
  let t=0;while(!(R>>t&1))t++;
  let e=1-(a>>t&1),ones=0;
  for(let j=0;j<L;j++){const i=(t+j)%L;if(R>>i&1)e=1-(a>>i&1);ones+=e;}
  if(ones===L-cycWeight(a,L))N++;
 }
 return N;
}
function cycWeight(a,L){let k=0;while(a){a&=a-1;k++;}return k;}
function choose(n,k){let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
function rho(r){let P=0n;for(let i=0;i<r;i++)P+=choose(r-1,i)**2n*4n**BigInt(r-1-i);return [P,3n**BigInt(2*r-1)];}
let total=0,loops=0;
for(let L=2;L<=12;L++)for(let a=1;a<(1<<L)-1;a++){
 const N=count(a,L),R=runs(a,L),[P,D]=rho(R.length/2), y=BigInt(N)*D-P*2n**BigInt(L), bound=R.reduce((n,l)=>n+(1n<<BigInt(L-l)),1n)*D;
 if((y<0n?-y:y)>bound)throw Error("long-run bound");
 if(L<=8){if(central(a,L)!==N)throw Error("reset identity");loops++;}
 total++;
}
console.log(JSON.stringify({total,loops,rho123:[1,2,3].map(r=>rho(r).join("/"))}));
```
