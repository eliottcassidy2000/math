# The tight distance-eight Collatz banks have exact limiting aperture sqrt(336/11)

The [simultaneous widened lift](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md) makes the [distance-eight increment](https://github.com/eliottcassidy2000/math/blob/e05c5d47fe62c71e0f1b254aee406e725903a424/research/collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md) physical. The question here is which square-root constant it costs. For each integer h≥1 the infimum limiting centered-square radius divided by the square root of the smallest order, among 37h-read banks of absolute distance 8h on the widened centered 30-wrap board, is **sqrt(336/11)** on both rails. This is with the true query-variable wrap cap, and the upper construction can even fit the entire square below it. The obstructing mask is 386, not the stock-limiting mask 584. This concerns the ten absolute bits, not the raw lower-versus-upper decoder or Collatz descent.

## Lower bound: a second signed cut identity

Use difference labels u∈[1,1023] and column masks m; write c_u(m)=parity(u&m). The 18 positive weights W below total 37 and charge each column at most 8. With d=8h and n=37h, equality forces every selected column to have charge 8 and every difference in W to have distance exactly d. In particular no zero mask can occur. The signed weights H below are supported on those same 18 differences and sum to 3. On the charge-eight columns the replay proves the identity

    sum_u H_u c_u(m) = 8 ([m=386] − [m=80]).

Writing x_m for selected counts consequently gives x_386 − x_80 = 3d/8 = 3h. This is a separate constraint from x_584=3h. It forces a higher product phase: mask 386 occurs only at slope 7392/242=336/11. Thus at least 3h products equal (336/11)N+O(D), where D=4^k is the widening factor and N is the least order. Since D/N tends to zero as the root grows, each demands radius at least (sqrt(336/11)−o(1)) sqrt(N). The bound applies also if D varies while the original root tends to infinity.

## Palette and attainment

In centered coordinate X=D(M+σ), write the ten smaller orders as ρ_i X−σ', and adjacent larger ones as ρ_i X−σ'+12D. Here σ=51/5 or 9/5, σ'=Dσ+(D−1)s, and 0<σ'<12D. For each phase θ=jρ_i, the active interval measured from θX is [-jσ',j(12D−σ')). Its two endpoints are ordered by j, so the nonempty supports at a phase are exactly the successive prefix masks of the decreasing j list, on either rail. Distinct groups separate for all sufficiently large original roots, uniformly in D after division by D. The smallest order is N=X−σ'; the cap is P<31N and no group of phase 31 contributes (only the least order could have index 31, and its strip begins at the cap). These facts give the complete list of thirty nonempty masks without a factor census.

The distance-eight bank B listed below has all phases ≤336/11 and multiplies by h. Choose interior offset intervals for each read, with three or more distinct products where prescribed; these intervals widen linearly in D, and the cited simultaneous quadratic-root lift realizes the finite selection on one genuine root on either rail. Choosing its rational factor ratios arbitrarily close to balanced gives an upper constant sqrt(336/11)+ε for every ε>0 and infinitely many roots. Take ε small enough that the entire square lies under 31N. This establishes an infimum, not an exact finite-root radius.

One conceptual difference from the [finite stock horizon](https://github.com/eliottcassidy2000/math/blob/5266bc12de21947e80c24e2906e05a922ebadbe6/research/collatz-moving-root-finite-capacity-540-and-mask-shortage-surcharge.md): mask 584 at phase 216/11 is sparse and determines a resource count; mask 386 at phase 336/11 determines geometric reach. Preserving the compressed incidence dictionary does not make these two bottlenecks interchangeable.

```js
const T=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]], B=[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]];
const W=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const H=[[783,2],[8,2],[2,3],[256,1],[960,-1],[383,-1],[32,1],[4,-3],[146,-3],[64,-2],[72,-1],[128,4],[16,-1],[36,3],[512,1],[520,-1],[895,-1]];
const A=new Map(), F=new Map();
const ck=(b,s)=>{if(!b)throw Error(s)};
for(let i=0;i<T.length;i++)for(let j=1;j<=30;j++){
 const [a,b]=T[i], h=242*j*a/b;
 ck(Number.isInteger(h),'phase denominator');
 if(h>=31*242)continue;
 if(!A.has(h))A.set(h,[]);
 A.get(h).push([i,j]);
}
for(const [h,Q] of A){
 let m=0;
 for(const [i,j] of Q.sort((x,y)=>y[1]-x[1])){
  m|=1<<i;
  if(!F.has(m))F.set(m,[]);
  F.get(m).push(h);
 }
}
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const cut=(m,L)=>L.reduce((s,[u,w])=>s+w*par(m&u),0);
ck(F.size===30,'palette size');
ck(W.reduce((u,[_,w])=>u+w,0)===37,'weight sum');
ck(H.reduce((u,[_,w])=>u+w,0)===3,'signed weight sum');
for(const m of F.keys()){
 const w=cut(m,W);
 ck(w<=8,'positive certificate');
 if(w===8)ck(cut(m,H)===8*((m===386)-(m===80)),'signed certificate');
}
ck(F.get(386).join(',')==='7392','unique 386 phase');
ck(Math.max(...B.map(([m])=>Math.min(...F.get(m))))===7392,'upper phase');
ck(B.reduce((s,[_,w])=>s+w,0)===37,'length');
ck(Math.min(...Array.from({length:1023},(_,i)=>cut(i+1,B)))===8,'distance');
console.log('30 masks, 1023 differences, exact aperture squared 336/11');
```
