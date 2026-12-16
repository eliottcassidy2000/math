# Constructive decoder for the exact physical Lucas fault bound

The [mixed-erasure distance theorem](ramanujan-gilbreath-aligned-pascal-mixed-erasure-distance.md) shows exactly how many physical corruptions are tolerable. Here is a decoder that attains the distance by operating on disjoint Boolean faces and decoding one high-address component at a time. It never searches the product of the component codes.

As in the distance theorem, write the pending array as f_a(t)=sum_s v_s(a)t^s, with v_s in an independent binary component code C_s on the high blocks A. Whole block deletions are known. Puncture each C_s on the surviving set B, and suppose those projections are injective on the original C_s. Let δ_s be the distance after puncturing, with zero codes ignored. On B the exact physical distance is D=min_s 2^(b−|s|)δ_s.

Process the low monomials in decreasing inclusion order (decreasing size suffices). At stage s, subtract the already decoded contributions from each available physical cell. In each surviving block a, partition the low cube into parallel s-faces: vary all bits of s, fix all bits outside s. Take the XOR over each face, reporting an erasure if any cell on it is erased. With no errors, each face parity equals v_s(a): a monomial contributes zero unless it contains s, and the strict supersets of s have already been subtracted. Monomials unrelated to s do not interfere.

Consequently the face reports are exactly a noisy copy of the repetition expansion of the punctured code C_s, with 2^(b−|s|) copies of each high coordinate. These faces are disjoint at this stage. A wrong face parity consumes at least one wrong physical cell; an erased face consumes at least one erased physical cell. Thus its fault score 2e_s+q_s is at most the original physical score 2e+q<D≤2^(b−|s|)δ_s. The repetition expansion has the distance on the right, so nearest decoding from its unerased reports returns the unique correct v_s on B. Recover its full vector through the injective puncturing map. Proceed by induction. Subtracting earlier *correct* coefficients preserves all physical errors and erasures; one need not divide the original error budget among the stages.

A decoder for the high code can take, for each surviving coordinate, the number of observed zero and one face parities as weights. Exhaustive weighted nearest-neighbor search separately per high code is enough for the correctness theorem. This replaces one search over all coefficient combinations by a sum of searches over individual component codes; it does not assert that arbitrary high-code decoding is efficient. The same proof accommodates an affine contribution from fixed past bits by subtracting it first.

This also makes the roles of two types of geometry explicit: the subset relation gives the triangular cancellation order, while the *face partition* supplies the physical fault accounting. Row reduction alone only gives the first. The decoder applies to the linear pending code, not to arbitrary integer or prime data.

## Replay

At b=2, use the example with high blocks 8,…,15 and the two nonzero components at low addresses 0 and 3. Try every transmitted word, no full block deletion or each single full-block deletion, and exhaust all error/erasure combinations with fault score below the exact surviving distance. The replay checks 104,484 reports.

```js
const n = (() => {
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function decode(b,codes,y){
 const L=1<<b,A=y.length,R=y.map(x=>x.slice()),ans=[];
 const order=[...codes.keys()].sort((s,t)=>wt(t)-wt(s)||t-s);
 for(const s of order){
  let cost=Infinity,best=null,ties=0;
  for(const x of codes[s]){
   let price=0;
   for(let a=0;a<A;a++)for(let v=0;v<L;v++)if(!(v&s)){
    let bit=0, erased=false;
    for(let u=s;;u=(u-1)&s){const z=R[a][v|u];if(z===null)erased=true;else bit^=z;if(!u)break;}
    if(!erased&&bit!==x[a])price++;
   }
   if(price<cost){cost=price;best=x;ties=1;}else if(price===cost)ties++;
  }
  if(ties!==1)throw Error("ambiguous coefficient");
  ans[s]=best;
  for(let a=0;a<A;a++)for(let t=0;t<L;t++)if((t&s)===s&&R[a][t]!==null)R[a][t]^=best[a];
 }
 return ans;
}
let cases=0;
for(let dropped=-1;dropped<8;dropped++){
 const blocks=Array.from({length:8},(_,i)=>8+i).filter((_,i)=>dropped!==i);
 const zero=blocks.map(()=>0),u=blocks.map(h=>+(3===(h&3))),v=blocks.map(h=>h&1);
 const codes=[[zero,u],[zero],[zero],[zero,v]],D=Math.min(4*u.reduce((a,b)=>a+b,0),v.reduce((a,b)=>a+b,0));
 for(let p=0;p<4;p++){
  const a=p&1,b=p>>1;const y=blocks.map((h,i)=>[0,1,2,3].map(t=>(a*u[i])^(t===3?b*v[i]:0)));
  function faults(start,budget){
   let z=decode(2,codes,y);if(z[0].join()!=codes[0][a].join()||z[3].join()!=codes[3][b].join())throw Error([dropped,p,start,budget]);cases++;
   for(let i=start;i<4*blocks.length;i++){
    const r=i>>2,c=i&3,old=y[r][c];
    if(budget>=1){y[r][c]=null;faults(i+1,budget-1);}
    if(budget>=2){y[r][c]=old^1;faults(i+1,budget-2);}
    y[r][c]=old;
   }
  }
  faults(0,D-1);
 }
}
return cases;
})();
if(n!==104484) throw Error(n);
```
