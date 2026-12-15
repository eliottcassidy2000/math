# Shifted collar tests double the common wheel defect-rate bound

The [two-end restart](https://github.com/eliottcassidy2000/each-problem/blob/991f9ff51805250451c8968f6c1eec526a27c6da/gilbreath/seven-prime-wheel-disjoint-end-eight-defect-certificate.md) supplies eight forced composites from the phase-zero windows of one period across the two ramps. The [bare-block check](https://github.com/eliottcassidy2000/math/blob/f82b368e06c46a30ee5a75ec771dc402806bb3ef/research/gilbreath_seven_prime_wheel_linear_defect_budget_20261215.md) allows arbitrary entrance and hence admits shifted windows too. Packing two such windows and their reflections into each of the long wheel periods gives the following uniform bound.

Let a sharp tent have parameter q, scale s coprime to 15, and all physical labels >29. If s omits any pair of the seven primes 7,11,13,17,19,23,29, its number of composite labels is at least
```
16 max(0, 1 + floor((q−8404)/10005)).
```
In particular at q=100,000 up to 159 composite labels still force at least six of the seven wheel factors into s. The old eight-per-period bound remains useful before the first new window fits; take the maximum, not the sum. This is not an exact asymptotic density nor a prime occurrence theorem.

## Disjoint shifted and reflected windows

For an omitted pair a,b put P=15ab. Normalize by s modulo P. Write v_h for the half-gap and t_h for the label on its right, with increments v_h−v_(h−1)=±h at rising time h and t_h−t_(h−1)=2v_h. The physical left-ramp label index is h+2. Both ramp reads may each use physical indices 0 through q+1 (the right read uses reflection and negation); these sets of physical labels are disjoint in a full tent.

Start a bare frontier at time S with arbitrary v_S and any unit t_S. If the frontier empties after L moves, the labels of physical indices S+2 through S+L+2 cannot all be units. There is a reflected copy within the period at indices P−S−L through P−S. Indeed on reversed time h set v'_h=v_(P−1−h) and t'_h=−t_(P−2−h). The gap jump at h comes from old jump number P−h, congruent to −h, and t'_h−t'_(h−1)=2v'_h. Thus the shifted window test also applies to the reflected indices, with negation preserving unit labels. The same intervals can be translated by any nonnegative multiple of P.

Here are the two shifted tests on each wheel with P>5002, as (start, exact least extinction length):
```
(a,b)       (S,L)       (S,L)
(13,29)     (750,93)    (1150,83)
(17,23)     (750,187)   (1150,207)
(17,29)     (750,229)   (1150,264)
(19,23)     (750,328)   (1150,270)
(19,29)     (750,278)   (1150,270)
(23,29)     (1600,363)  (2050,372)
```
Their four intervals and the original restart interval [0,E+2] are disjoint in each period: the latter ends by 719, the two direct intervals lie below mid-period, and the reflected ones lie above. Each shifted or reflected interval forces one composite independently on that physical label block; the restart forces four by the previous three-defect extinction table. Thus each ramp supplies eight nonunits, doubling to sixteen over the two ramps. The last physical index needed in period zero is at most 8405 (on (23,29)), so the period beginning at kP is covered for q≥kP+8404. Uniformly P≤10005.

For P≤5002, take two original restart blocks per ramp for each period we propose to count. If N=1+floor((q−8404)/10005)>0, the 2N-th restart ends by (2N−1)P+719≤10004(N−1)+5721≤q+1. This gives the same sixteen per counted period. Counting across wheels is not required: apply the bound to the one omitted pair.

## Replay of the shifted bare tests

```js
function bare(a,b,start,cap){
 const P=15*a*b,N=BigInt(P),one=1n,mask=(one<<N)-one;
 let U=0n;for(let t=P-1;t>=0;t--)U=(U<<one)|BigInt(+(t%3&&t%5&&t%a&&t%b)>0);
 const sh=Array.from({length:P},(_,v)=>BigInt(2*v%P)),rest=sh.map(x=>N-x);
 let A=Array(P).fill(U),G=Array(P).fill(0n);
 for(let q=1;q<=cap;q++){
  let alive=false,h=(start+q)%P;
  for(let v=0;v<P;v++){
   let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;
   const z=A[a]|A[b],w=(((z<<sh[v])|(z>>rest[v]))&mask)&U;
   G[v]=w;if(w)alive=true;
  }
  if(!alive)return q;[A,G]=[G,A];
 }
 return null;
}
const checks = [
 [13,29,750,93],[13,29,1150,83],[17,23,750,187],[17,23,1150,207],
 [17,29,750,229],[17,29,1150,264],[19,23,750,328],[19,23,1150,270],
 [19,29,750,278],[19,29,1150,270],[23,29,1600,363],[23,29,2050,372]
];
for (const [a,b,s,L] of checks) if(bare(a,b,s,L)!==L) throw Error([a,b,s,L]);
```
