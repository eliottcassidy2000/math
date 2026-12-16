# Exact fixed-CRT loss tolerance for the leading cap-83 row

The leading shift-30 cap-83 start leaves 39 unresolved sites. [First clearance](https://github.com/eliottcassidy2000/math/blob/af0f7788220a3efc0ae00a9a93974681c7684eae/research/littlewood-gilbreath-cap83-first-clearance-matching.md) requires cap 223. The [unavailable-prime ladder](https://github.com/eliottcassidy2000/math/blob/caf049637bceda8dd6e68a89c87968a99e813d8f/research/gilbreath-shift-thirty-cap83-lead-row-colored-pair-reserve.md) gives 229 and 239 if one or two losses are announced **before** CRT phases are chosen. What if the phases are fixed **before** any losses? The exact cap then jumps to **421 for one loss** and **653 for two**.

More generally, let r be the number of secondary hits required on each of the 39 sites (r−1 arbitrary losses after phases are fixed). The cap is the prime number k in the ordered list of primes strictly above 83, where

    k=25 if r=1; k=59 if r=2; k=39r−21 if r≥3.

The cap-83 prefix is trusted. No robustness against deleting its own earlier primes is asserted.

## Lower bound: two disjoint forbidden sets of worthwhile doubles

Every legal residue above 83 hits at most two live sites, and exactly 21 primes have any legal two-site residue. This is a finite check: above 335 every live half-offset is distinct from each other live site and from the endpoints. Given any r-fold cover, select exactly r hits per site. A secondary prime can contribute at most one selected hit unless it contributes a *selected double*. Thus k ≥ 39r−number of selected doubles, giving the bound for r≥3.

For r=2 there cannot be 20 selected doubles, for two separate reasons:

1. The only pair at each of 191,239,293 contains site 308; selecting all three would overfill it.
2. The unique pairs at 127 and 283 hit 20; the unique pairs at 199 and 283 hit 303. Every pair at 163 uses either 20 or 303. Thus 127,163,199,283 cannot all be selected doubles.

The two forbidden sets of prime labels are disjoint, so at most 19 selected doubles are possible. Hence k≥78−19=59. This argument still permits actual overcoverage: it is the r *selected* hits per site that do the counting.

## Upper bound: two exact CRT assignments, then repetition by clean primes

The replay checks explicit witnesses with 59 and 96 primes at r=2 and r=3. There are exactly two and three selected hits at each site respectively. The residue selections were found by choosing the double-hit banks with vertex capacities, then matching unused primes to the remaining copies of sites. No matching solver is needed to verify the displayed assignments. Since the cap-653 witness has used all 21 possible double primes, each additional block of 39 primes is clean and can be assigned one-to-one to the sites. This adds one hit per site and 39 primes exactly, matching the lower bound for all r≥3. The r=1 value and its distinct-slot obstruction are from the linked first-clearance proof.

This is a fixed CRT composite-interior guarantee under erasure, not a statement that any of the protected endpoints is prime. It separates a repair *after identification of a bad prime* from a phase assignment that protects against every later loss simultaneously.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335], X=69797929287393764063439298823113n;
const P=[];for(let q=2;q<=653;q++)if(P.every(p=>p*p>q||q%p))P.push(q);
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&P.filter(q=>q<=83).every(q=>(X+2n*BigInt(x))%BigInt(q)));
const mod=(x,q)=>(x%q+q)%q;
const A=P.filter(q=>q>83).map(q=>{
 const e=new Set(E.map(x=>x%q)),m=new Map();
 for(const x of R)if(!e.has(x%q)){const k=x%q;(m.get(k)??(m.set(k,[]),m.get(k))).push(x);}
 return [q,m];
});
const pairs=q=>[...A.find(z=>z[0]===q)[1].values()].filter(g=>g.length===2);
if(R.length!==39||A.some(([q,m])=>[...m.values()].some(g=>g.length>2))||
 A.filter(([q,m])=>[...m.values()].some(g=>g.length===2)).length!==21||
 [191,239,293].some(q=>pairs(q).length!==1||!pairs(q)[0].includes(308))||
 [[127,20],[283,20],[283,303],[199,303]].some(([q,x])=>pairs(q).length!==1||!pairs(q)[0].includes(x))||
 pairs(163).some(g=>!g.includes(20)&&!g.includes(303)))throw Error("lower certificate");
const W=[[120,140,117,104,63,50,68,300,63,120,50,69,300,2,20,288,288,15,2,294,258,257,104,228,237,258,228,224,69,222,222,224,209,207,204,204,198,20,15,198,189,170,147,147,140,132,132,123,123,119,119,117,105,105,102,102,68,48,48],[15,50,69,104,63,50,2,20,63,20,50,69,300,2,140,258,300,15,2,117,288,300,104,294,294,288,257,258,69,258,257,288,257,237,237,237,228,20,15,228,224,224,224,222,222,222,218,218,209,209,209,207,207,204,204,204,198,198,198,194,189,189,183,183,170,159,147,140,140,132,132,132,123,123,123,120,120,120,119,119,119,117,117,105,105,105,102,102,102,68,68,68,63,48,48,48]];
for(let i=0;i<2;i++){
 const demand=i+2,v=W[i], count=new Map(R.map(x=>[x,0]));
 for(let j=0;j<v.length;j++){
  const [q,m]=A[j],g=m.get(v[j]%q);
  if(!g?.includes(v[j]))throw Error("bad residue");
  for(const x of g)count.set(x,count.get(x)+1);
 }
 if(v.length!==[59,96][i]||A[v.length-1][0]!==[421,653][i]||
    [...count.values()].some(x=>x!==demand))throw Error("cover");
 // Rebuild one physical class: for each q use X_new = -2*v[j] mod q.
 let M=P.filter(q=>q<=83).reduce((a,q)=>a*BigInt(q),1n), b=X;
 for(let j=0;j<v.length;j++){const p=A[j][0],q=BigInt(p);let k=0n;
  while((b+M*k+2n*BigInt(v[j]))%q!==0n)k++;b+=M*k;M*=q;
 }
 if(P.slice(0,P.indexOf([421,653][i])+1).some(q=>E.some(x=>(b+2n*BigInt(x))%BigInt(q)===0n)))throw Error("endpoint");
 if(R.some(x=>A.slice(0,v.length).filter(([q])=>(b+2n*BigInt(x))%BigInt(q)===0n).length!==demand))throw Error("physical multiplicity");
}
```
