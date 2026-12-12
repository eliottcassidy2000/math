# The exact weighted sampling envelope on all six-type corner rays

This concerns the **one-representative weighted sampling lower bound** for the six-type full seam. It does not assert that the corresponding physical minimizer can always clone the sampler. Let the six populations, in Gauss's order ABC, ACB, BAC, BCA, CAB, CBA, each be either (u) or (tu), with (u>0, t≥1). Call a type heavy if it takes the latter value. Use the six balanced clone signatures of [Gauss's factor-two theorem](https://github.com/eliottcassidy2000/math/blob/07ae1099a4eee85d02361b9cf0b05bcd3fda8d41/05-knowledge/results/gauss_erdos151_full_seam_factor_two_unequal_population_formula_20261212.md) as the reference, and write B for the least of their sampled cross costs.

Then the sampled optimum has the following exact correction to B, in units of (u²):

| Heavy types | Correction |
|---|---:|
| Exactly one of the three doubled-word types ABC, BCA, CAB, and no other heavy type | min(0, 8−2t) |
| Exactly two of those doubled-word types, and no other heavy type | min(0, −t²+4t−1) |
| Every other heavy pattern | 0 |

Thus **2+√3** is the sharp common threshold on the 64 two-level rays, with the first failure always coming from two heavy doubled types. A lone heavy doubled type fails only above 4. Populations with three or more distinct levels are not covered; the corner theorem does **not** prove sampling exact on the entire box of ratio 2+√3. Where the correction is zero, one of the six bundled clone schedules attains the lower bound physically, so the physical formula is exact there. Where the correction is negative it describes the sampler only. The two-heavy expression recovers the skew lower-bound gap in [Kaczynski's family](https://github.com/eliottcassidy2000/math/blob/d9cb46a74e5178c80afdc65316ac2769fcfead5d/05-knowledge/results/kaczynski_erdos151_skew_full_seam_sampling_gap_exact_20261212.md).

## Proof and exact replay

For each heavy mask apply the exact ordered-move normal form with just one representative of each type. Each cross contact contributes 1, t, or t² depending on whether zero, one or two of its types are heavy. At each schedule state and for each pair of linear and quadratic coefficients, keep only the smallest constant coefficient. This loses no candidate that can be optimal, since any continuation adds the same triple of coefficients. The normal form enumerates all possible sampled cross costs within this dynamic program.

The balanced reference has the common baseline plus two extra terms, each in {1,t,t²}. Lexicographic order by quadratic then linear coefficient picks the least polynomial for all t≥1: the only potentially ambiguous comparison is t²+1 versus 2t, resolved by (t−1)²≥0. Subtract this reference from each terminal polynomial. The 64 programs leave 8,449 terminal coefficient triples after merging equal slopes. On an interval a quadratic is nonnegative iff its finite endpoint values and any interior convex minimum are nonnegative, also checking growth on an unbounded interval. At the algebraic breakpoint evaluate the exact sign a+b√3 by comparing a² with 3b² if their signs are opposite. The replay tests each claimed branch and finds an attainable matching terminal coefficient triple for every nonzero branch. No floating-point scan is used for the certificate.

```js


const orders=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],K=[1,4,16,64,256,1024], pred=u=>(u+2)%3;
const q=r=>[...Array(r).keys()];
const states=q(4**6).map(s=>{
 let c=K.map(k=>Math.floor(s/k)%4);
 let placements=orders.map((O,i)=>O.slice(0,c[i]));
 let moves=[];
 let sing=[];
 for(let i=0;i<6;i++)if(c[i]<3){let u=orders[i][c[i]], v=placements.flatMap((L,j)=>j!==i&&L.includes(pred(u))?[j]:[]);
  moves.push([s+K[i],0,[[i,v]]]);}
 for(let u=0;u<3;u++){
  let V=c.flatMap((x,i)=>x<2&&orders[i][x]===u&&orders[i][x+1]===(u+1)%3?[i]:[]);
  for(let m=1;m<(1<<V.length);m++){
   let I=V.filter((i,j)=>m>>j&1),vs=I.map(i=>[i,placements.flatMap((L,j)=>j===i?[]:[...(L.includes(pred(u))?[j]:[]),...(L.includes(u)?[j]:[])])]);
   moves.push([s+I.reduce((z,i)=>z+2*K[i],0),I.reduce((z,i)=>z|1<<i,0),vs]);
  }
 }
 return moves;
});
const DB=(1<<0)|(1<<3)|(1<<4);

const Q=128;
const Pairs=[[1,2,0,1],[1,2,0,2],[2,5,2,3],[2,5,3,5],[1,5,1,4],[1,5,4,5]];
function sqsign(a,b){ // sign a+b*sqrt(3)
 if(!a)return Math.sign(b);if(!b||Math.sign(a)===Math.sign(b))return Math.sign(a);
 return Math.sign(a)*(Math.sign(a*a-3*b*b));
}
function ray(j){
const hs=q(6).map(i=>j>>i&1);
const F=states.map(H=>H.map(([t,b,V])=>{let a=0,z=0;for(const [i,L] of V)for(const k of L){const w=hs[i]+hs[k];if(!w)a++;else if(w===1)z++;else z+=Q;}return [t,a,z];}));
const B=[0,0,0];for(let i=0;i<6;i++)for(let k=i+1;k<6;k++)B[hs[i]+hs[k]]+=2;
const add=Pairs.map(([a,b,c,d])=>{const h=[0,0,0];h[hs[a]+hs[b]]++;h[hs[c]+hs[d]]++;return h;}).sort((a,b)=>a[2]-b[2]||a[1]-b[1])[0];for(let i=0;i<3;i++)B[i]+=add[i];
let M=Array.from({length:4096},()=>new Map);M[0].set(0,0);
for(let i=0;i<4095;i++){
 for(const [u,v] of M[i])for(const [t,a,z] of F[i])if((M[t].get(u+z)??100)>v+a)M[t].set(u+z,v+a);
 M[i].clear();
}
let n=0;const touch=[],bad=[],deltas=[];
for(const [z,v] of M[4095]){
 n++;
 const C=v-B[0],D=z%Q-B[1],A=(z/Q|0)-B[2];deltas.push([C,D,A]);
 // R = 2 + sqrt(3), R^2 = 4 R - 1
 if(A+D+C<0||sqsign(C+7*A+2*D,4*A+D)<0||
    (A>0&&-D>2*A&&sqsign(-D-4*A,-2*A)<0&&4*A*C-D*D<0))bad.push([C,D,A]);
 if(!sqsign(C+7*A+2*D,4*A+D)&&(A||D||C))touch.push([C,D,A]);
}
return {j,n,B,bad,touch,deltas};
}
function evalAt([C,D,A],[p,q]){return sqsign(C+D*p+A*(p*p+3*q*q),D*q+2*A*p*q);}
function check(d,lower,upper){
 if(evalAt(d,lower)<0||upper&&evalAt(d,upper)<0)return false;
 const [C,D,A]=d;
 if(!upper&&(A<0||A===0&&D<0))return false;
 if(A>0&&sqsign(-D-2*A*lower[0],-2*A*lower[1])>0&&
    (!upper||sqsign(-D-2*A*upper[0],-2*A*upper[1])<0)&&4*A*C-D*D<0)return false;
 return true;
}
const all=q(64).map(ray);
if(all.reduce((s,x)=>s+x.n,0)!==8449)throw Error("coefficient census");
for(const {j,deltas} of all){
 const one=[1,8,16].includes(j),two=[9,17,24].includes(j),
  x=one?[8,-2,0]:two?[-1,4,-1]:null,limit=one?[4,0]:[2,1];
 if(!deltas.some(z=>z.join()==="0,0,0"))throw Error("missing baseline");
 if(x&&!deltas.some(z=>z.join()===x.join()))throw Error("missing nonzero branch");
 for(const d of deltas){
  if(!check(d,[1,0],x?limit:null)||x&&!check(d.map((v,i)=>v-x[i]),limit,null))
    throw Error(JSON.stringify({j,d,x}));
 }
}
```
