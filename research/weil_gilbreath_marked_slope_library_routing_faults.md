# Route to a marked-entrance tent library without identifying the entrance

Use the [exact 15-probe slope table](https://github.com/eliottcassidy2000/math/blob/6a0dc5203b73d843f8b1794ca6f82c0faa4e1153/research/gilbreath-marked-span-slope-observer-banks.md) and the [exact library sizes for entrance subsets](https://github.com/eliottcassidy2000/math/blob/c6743f1b3e47a791e5fe71c11b98d7cc3912afe3/research/weil_gilbreath_marked_entrance_library_portfolio.md). The hidden entrance is one of the eight units mod 30. First read a fixed bank of distinct scale phases mod 15. After seeing its reports, choose any shape library covering the still-possible entrances, using at most B words. The receiver need not identify the actual entrance and is not restricted to a preselected portfolio.

**One clean query suffices at B=21.** Its phase is 8, uniquely. The four slopes 234,62,76,106 leave respectively {1,29}, {7,19}, {11,17,23}, {13}, each requiring a library of at most 21 words. Identification needs two queries. At B=20 routing still needs two, and B≤19 is impossible even after identification.

Here are exact fault budgets for several small independent report counts. Erasures are marked and never remap a slope to another. All probes are distinct.
```
(e lies, s erasures)   (0,0) (0,1) (0,2) (0,3) (1,0) (1,1) (1,2) (2,0)
max 20 library words       2     3     5     6     5     6     8     8
max 21 library words       1     3     4     5     4     5     7     7
```

## The forbidden entrance subsets

A reported word can be routed exactly iff the set of entrances compatible with its faults fits a library. By monotonicity this is equivalent to saying that no *minimal* over-budget subset has a common noisy transcript. At cap 20 all minimal obstructions are pairs, so their separation can be checked by ordinary pairwise distance. At cap 21 there are six forbidden pairs and **two minimal forbidden triples**, {13,17,19} and {17,19,23}. Pairwise separation alone would not certify that cap. For each triple, scan nonconstant coordinates: one can either erase that coordinate globally, or pick an output and debit one wrong reply from each disagreeing candidate. An output not present among the three never helps, as it would debit all three instead of a subset. Stop successfully if all remaining coordinates can be answered without overrunning any budget. Constant coordinates can always be answered honestly.

The following exact replay checks the 32,768 phase subbanks using the explicit minimal obstructions obtained from the union formula. A bank works exactly when none of the over-budget subsets can hide. It covers both the upper and lower counts.
```js
const U=[1,7,11,13,17,19,23,29],T=[[25,25,25,29,25],[38,38,117,38,38],[31,53,31,117,31]];
const R=Array.from({length:15},(_,s)=>U.map(u=>2*T[s*u%3][s*(u**3)%5]));
const A=[
[[1,7],[7,11],[7,13],[1,17],[11,17],[13,17],[1,19],[7,19],[11,19],[13,19],[17,19],[7,23],[17,23],[19,23],[1,29],[7,29],[11,29]],
[[1,7],[7,11],[7,13],[1,19],[11,19],[13,17,19],[7,23],[17,19,23]]
];
const pc=(k)=>{let c=0;while(k){k&=k-1;c++;}return c;};
const make=(z)=>R.map(r=>z.map(u=>r[U.indexOf(u)]));
const test=(bank, table,e,s)=>{
 const V=table.filter((r,i)=>(bank>>i&1)&&new Set(r).size>1);
 if(table[0].length===2)return V.length>2*e+s;
 function hide(i,a,b,c,er){
   if(Math.min(a,b,c)<0)return false;
   if(i===V.length)return true;
   if(V.length-i>a+b+c+er)return false;
   if(er&&hide(i+1,a,b,c,er-1))return true;
   const r=V[i];return [...new Set(r)].some(x=>hide(i+1,a-(r[0]!==x),b-(r[1]!==x),c-(r[2]!==x),er));
 }
 return !hide(0,e,e,e,s);
};
const result=[];
for(const E of A){
 const D=E.map(make),z=[];
 for(const [e,s] of [[0,0],[0,1],[0,2],[0,3],[1,0],[1,1],[1,2],[2,0]]){
  let h=99,b=0,ways=0;
  for(let m=0;m<1<<15;m++){
    const n=pc(m);
    if(n>h||!D.every(x=>test(m,x,e,s)))continue;
    if(h>n){h=n;b=m;ways=0;}ways++;
  }
  z.push([h,Array.from({length:15},(_,i)=>i).filter(i=>b>>i&1),ways]);
 }
 result.push(z);
}
const wanted=[[2,3,5,6,5,6,8,8],[1,3,4,5,4,5,7,7]];
for(let i=0;i<2;i++)if(result[i].map(x=>x[0]).join()!==wanted[i].join())throw Error(result);
```
This observer queries the **admissibility chart**. It is not a method of identifying a prime entrance from prime occurrences, and it is not a noisy arithmetic assertion about the gap values.
