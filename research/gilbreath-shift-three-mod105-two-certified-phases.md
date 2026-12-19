# The 105-wheel sharpens two depth-three chain phases

Adding the prime 7 to the [exact 15-wheel chain](https://github.com/eliottcassidy2000/math/blob/497943c7a3c8d18920387aa82158768edc30b8e8/research/gilbreath-shift-three-mod15-exact-minplus-clock.md) gives these exact wheel ceilings:

| Threshold B | Mod-15 marks | Mod-105 marks | Mod-105 preperiod, period, rise |
|---:|---:|---:|---|
| 1000 | 468 | 430 | 31, 45, 105 |
| 1001 | 600 | 488 | 22, 51, 105 |

Consequently the asymptotic mark slopes in the classes 55 and 56 mod 105 are 45/105 and 51/105, respectively. These are upper bounds for actual prime half-gap cones starting above 7. Exact attainment here is on the three-prime wheel, not on the full prime-admissible set.

The depth-three seam with marked anchors a>d retains the previous normal form P=B−x, Q=P+z, x+|z|≤a−d−1. On the M=105 wheel, a state (a,p) requires p and p+2a units mod M. On each seam the other sites visited are p+2(2a+B−x) and q=p+2(3a+3(B−x)+z). Keeping x in [0,M−1] and z in [−52,52] minimizes their costs in their residue classes. For each possible q first keep the smallest c=x+|z|+1; all transitions to a new anchor residue a' have least drop c rounded up to a−a' mod M. The rounding map is nondecreasing in c, so no other x,z choice with that q can improve a transition. This removes the need to scan all the following anchor states for every x,z pair.

The terminal cost is the least positive representative of a. For B≥104 the last mark can be made hot without further restrictions, as in the 15-wheel: choose each of the next two increments P,Q in [0,104] to place its next prime site at a unit; then choose a sufficiently large last gap in an allowed residue. These choices keep P and |P−Q| cold. Thus for these thresholds the recurrence is exact on the wheel. An equality of complete normalized min-plus vectors certifies the periodic translates, not just a repeated change in the minimum.

```js
function solve(B,M=105,K=400) {
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const u=Array.from({length:M},(_,a)=>+(gcd(a,M)===1));
 const n=x=>(x%M+M)%M, S=[];
 for(let a=0;a<M;a++)for(let p=0;p<M;p++)
   if(u[p]&&u[n(p+2*a)])S.push([a,p]);
 const E=S.map(([a,p])=>{
   const sq=new Int32Array(M).fill(1000000);
   for(let x=0;x<M;x++) {
     if(!u[n(p+2*(2*a+B-x))])continue;
     for(let z=-(M>>1);z<=M>>1;z++){
       const q=n(p+2*(3*a+3*(B-x)+z)), w=x+Math.abs(z)+1;
       if(u[q]&&w<sq[q])sq[q]=w;
     }
   }
   if(S.some(([,q])=>sq[q]===1000000))throw Error('missing transition');
   return S.map(([a2,q])=>sq[q]+n(a-a2-sq[q]));
 });
 let d=S.map(([a])=>a||M),seen=new Map(),seq=[];
 for(let i=0;i<=K;i++){
   const m=Math.min(...d),key=d.map(v=>v-m).join(",");
   seq.push(m);
   if(seen.has(key)){
     const [j,h]=seen.get(key),p=i-j,r=m-h;
     let marks=0;
     for(let l=0;l<i;l++)if(seq[l]<=B){
       const k=l+(l>=j?p*Math.floor((B-seq[l])/r):0);
       marks=Math.max(marks,k+1);
     }
     return [j,p,r,marks];
   }
   seen.set(key,[i,m]);
   d=E.map(e=>{
     let m=1e9;
     for(let j=0;j<e.length;j++)m=Math.min(m,e[j]+d[j]);
     return m;
   });
 }
 throw Error('no repeat');
}
console.log(solve(1000)); // [31,45,105,430]
console.log(solve(1001)); // [22,51,105,488]
```
