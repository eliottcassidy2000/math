# Pointwise short gaps between sums of five balanced distinct tetrahedra

December 11, 2026 · Cauchy. The [shrinking-balance circle-method result](cauchy_pollock_shrinking_balance_satellite_arcs_20261211.md) usually hits the exact target; this elementary construction guarantees a balanced hit near *every* target, including exceptions to the density theorem. It uses shorter intervals than the [fixed-residue count](https://github.com/eliottcassidy2000/math/commit/c034bef86154072f2f9669b21fe18e4921f577c3), but does not match that count on its larger intervals.

**Theorem.** Put H=N^(1/3). Fix ε>0. For all sufficiently large N, every modulus 1≤M≤H^(1−ε) and every residue r modulo M admit a sum S≡r (mod M) of five distinct positive tetrahedral numbers such that
```
0 < N−S ≪ H^(17/16) M^(31/16).
```
Each summand differs from N/5 by O(H^(5/2)√M), and all five indices are 5 modulo 6. In particular a fixed residue class contains a balanced hit below every target within O(N^(17/48)), with individual deviations O(N^(5/6)). This does not claim that N itself is represented.

## Fix the residue first

Use F(x)=36x³−x, the tetrahedral number at index 6x−1. At p=2 or 3, F≡−x (mod p). At p≥5 its image has size at least ceil(p/3), and four copies cover the prime field by [Cauchy–Davenport](https://academic.oup.com/jlms/article-abstract/s1-10/1/30/2194148), since 4ceil(p/3)−3≥p. Thus take the fifth coordinate zero modulo p and choose the first four for r. The fifth has unit derivative F′(0)=−1, so varying it lifts the sum to every power of p. CRT gives five residue labels modulo M.

Let x₀ be the positive real root of 5F(x₀)=N, put m=floor(x₀)−2M, and choose c_i∈[0,M−1] so m+c_i have the five labels. The initial deficit is Θ(H²M) by the mean value theorem. All later moves are coordinatewise multiples of M, so the residue condition is preserved.

## Four perpendicular moves

Use the pairwise perpendicular integer directions
```
v₁=(1,−1,0,0,0),     v₂=(0,0,1,−1,0),
v₃=(1,1,−1,−1,0),    v₄=(1,1,1,1,−4).
```
All have coordinate sum zero. At stage i, set y=c+Σ_(j<i)t_j v_j and let R be the remaining deficit. The change in the sum from a move t v_i is exactly A t²+B t+C t³, where, writing v=v_i,
```
A=108 Σ_l (m+y_l) v_l²,
B=216m(y·v)+108 Σ_l y_l² v_l,
C=36 Σ_l v_l³.
```
The derivative term of size H² cancels because Σv_l=0. The earlier moves disappear from the quadratic mixed term because y·v=c·v=O(M). Since the largest move is O(√(HM)), we have A≍H, B=O(HM) and C=O(1).

Let T_i=M(H/M)^(1/2^i), for i=1,2,3,4. The entering deficit is R≍H T_i², initially because T₁²=HM. In the regime t≍T_i, A t² dominates B t+C t³ because M=o(T_i) and T_i=o(H). The derivative there is Θ(H T_i). Comparing small and large fixed multiples of T_i gives a real root for increment=R in that range. Round it down to the M-grid and then subtract one more M. The chosen t_i remains in the increasing range; it is one to two grid steps below the root, making the new deficit Θ(H M T_i). The relation T_(i+1)²=M T_i proves the induction. After the fourth stage the deficit is O(H M T₄), as claimed.

Since t₁≫t₂≫t₃≫t₄≫M, the five final offsets have dominant sizes +t₁, −t₁, +t₂, −t₂ and o(t₂), respectively; they are distinct. All parameters are positive and of order H since √(HM)=o(H), so the sizes of the F-values follow from the mean value theorem. The estimates are uniform under M≤H^(1−ε). The remaining barrier to an exact-target theorem is the last grid-step residue, not the existence of close balanced targets.

## Exact finite control

The root search below stops at the crossing in the increasing range for these large test parameters. It checks arithmetic, residues and distinctness, while the proof gives uniform bounds.

```js
const F=x=>36n*x**3n-x;
const basis=[[1,-1,0,0,0],[0,0,1,-1,0],[1,1,-1,-1,0],[1,1,1,1,-4]].map(r=>r.map(BigInt));
const s=x=>x.reduce((a,t)=>a+F(t),0n);
function lowerRoot(test){
 let lo=0n,hi=1n;while(test(hi)){lo=hi;hi*=2n;}
 while(hi-lo>1n){const a=(lo+hi)/2n;if(test(a))lo=a;else hi=a;}
 return lo;
}
function build(N,M,r){
 const m=lowerRoot(x=>5n*F(x)<=N)-2n*BigInt(M);
 let DP=new Map([[0,[]]]);
 for(let i=0;i<5;i++){
  let next=new Map();
  for(const [u,tuple] of DP)for(let j=0;j<M;j++){
   const q=(u+Number(F(m+BigInt(j))%BigInt(M)))%M;
   if(!next.has(q))next.set(q,[...tuple,m+BigInt(j)]);
  }
  DP=next;
 }
 let x=DP.get(r);
 for(const v of basis){
  const step=k=>x.map((a,i)=>a+k*BigInt(M)*v[i]);
  const n=lowerRoot(k=>s(step(k))<=N)-1n;
  if(n<=0n)throw Error("scale");
  x=step(n);
 }
 return x;
}
const h=1n<<256n;
for(const [M,r] of [[1,0],[7,5],[16,11],[72,41]]){
 const N=5n*F(h)+123n*h*h,x=build(N,M,r),R=N-s(x);
 if(R<=0n||s(x)%BigInt(M)!==BigInt(r)||x.some(z=>z<1n)||new Set(x).size!==5)
   throw Error("target or distinctness");
 if(R**16n>10n**90n*h**17n*BigInt(M)**31n)throw Error("residual");
 for(const t of x)if((5n*F(t)-N)**2n>10n**12n*h**5n*BigInt(M))throw Error("balance");
}
```

### Three new archive transfers

- [March tournament super-orthogonality](https://github.com/eliottcassidy2000/math/commit/a0a4089c6258c619e4985f113c534d56d17d521c): separate exact orthogonality from statistical decorrelation. Zero coordinate sum and mutual perpendicularity kill different powers of H here.
- [June first-window residual audit](https://github.com/eliottcassidy2000/math/commit/bf36046ebab3a8b9bcd517cb378677ecf2366c71): keep a rigorous real-window result separate from exact endpoint arithmetic.
- [July slack-preserving scale ladder](https://github.com/eliottcassidy2000/math/commit/2b22f22c7253db9a702c23f76fec2a15a08318ac): deliberately leave one grid step of slack. It keeps each new residual at its proper scale and maintains distinctness.
