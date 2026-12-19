# All 256 elementary rules yield exactly 143 public singleton space-time orbits

Run every binary radius-one rule on the full line from one live origin in a zero background. Two rules are equivalent if the full **oriented** space-time diagrams agree at every tick, including the uniform outside background. Wolfram [reported 143 complete patterns](https://wolframscience.com/nks/notes-6-6--uniqueness-of-patterns-in-cellular-automata/). The finite certificate below confirms **143** orbits and shows that agreement through tick **4** already forces agreement forever; tick 3 is insufficient. This is not a classification by center column alone, or by moving-edge data alone.

| Last observed tick | Distinct prefixes |
| ---: | ---: |
| 0 | 1 |
| 1 | 16 |
| 2 | 112 |
| 3 | 136 |
| 4 | 143 |

Class multiplicities: 118 singleton classes, 13 classes of size two, four of size four, four of size eight, and four of size sixteen. Left-right reflection fixes 35 orbits and exchanges the other 108 in 54 pairs; quotienting by reflection leaves 89. Rule 30 is a singleton class; the Rule 90 class is [18,26,82,90,146,154,210,218], as in [Paley's readback census](https://github.com/eliottcassidy2000/math/blob/5117f657330bb8f76c37413408d0243e51e63a01/research/elementary-rules-two-site-period-lift-census.md).

## Why no further split is possible

For 18 of the 25 nonsingleton classes, three-letter spatial languages give finite invariance certificates. For the least rule of a class, collect the triples seen through tick 8, beginning at tick zero except for representatives 14 and 84, where we begin at tick one. All class members agree on those triples. Test every five-letter word with its three triples in that language: the output triple still belongs to the language. This proves invariance and identical future rows, not just equality through an experimental horizon.

The seven other class representatives have simple spatial formulas, and every member of its class acts identically on all formula rows:

- Rules 6/20: a singleton at even t becomes a two-cell block at odd t. For 6 the left endpoint is −t; for its reflection 20 it is t−(t mod 2). The local update on the single live cell and the adjacent pair verifies both transitions with zero outside.
- Rule 18: the checkerboard support x+t even is invariant. It permits just 000, 001, 010, 100, 101. Rule 18 and the other members of its class act as Rule 90 on these triples. The row is therefore Pascal parity: position x is lit iff |x|≤t, x+t even, and the one-bits of (x+t)/2 lie among those of t.
- Rule 50: every site x with |x|≤t and x+t even is lit. Existing lit sites see 010 and turn off; interior new lit sites see 101, and the two new endpoints see 001 and 100. The exterior sees 000.
- Rules 206/220/222: the respective all-live intervals are [−t,0], [0,t], [−t,t], with zero outside. The update retains an interval's interior (111); in a run of length at least two its ends see 011 and 110, and outside it sees 001 or 100 at the expanding edges. The first update is checked on 001,010,100. That gives the claimed three expansion speeds and identical updates within each class.

Thus tick 4 distinguishes different full orbits, and all same-prefix rules stay together. Each orbit class is also a subcube in the eight-bit table: fix the bits for triples actually encountered, and the other bits are freely interchangeable. As there are no further splits, all its live rule-table bits are already visited before tick four.

## Standalone replay

```js
function step(r,s,b){
 const q=[];
 for(let j=-1;j<=s.length;j++) q.push(r>>((s[j-1]??b)*4+(s[j]??b)*2+(s[j+1]??b))&1);
 return [q,r>>(7*b)&1];
}
function trace(r,M){
 let s=[1],b=0,A=[];
 for(let t=0;t<=M;t++){A.push([s,b]);[s,b]=step(r,s,b);}
 return A;
}
function classes(M){
 const m=new Map();
 for(let r=0;r<256;r++){const key=JSON.stringify(trace(r,M));if(!m.has(key))m.set(key,[]);m.get(key).push(r);}
 return [...m.values()];
}
function mask(A,T){
 let m=0;
 for(const [s,b] of A.slice(T))for(let i=-2;i<=s.length+1;i++)
   m|=1<<((s[i-1]??b)*4+(s[i]??b)*2+(s[i+1]??b));
 return m;
}
function formulas(r,t){
 if(r===6||r===20){const a=r===6?-t:t-t%2;return i=>+(i>=a&&i<=a+t%2);}
 if(r===18)return i=>+(Math.abs(i)<=t&&((i+t)&1)===0&&((((i+t)/2)&~t)===0));
 if(r===50)return i=>+(Math.abs(i)<=t&&((i+t)&1)===0);
 if([206,220,222].includes(r))return i=>+(i>=(r===220?0:-t)&&i<=(r===206?0:t));
 throw Error(r);
}
const cs=classes(4), ex=[6,18,20,50,206,220,222];
let spec={},local=0;
for(const g of cs){
 spec[g.length]=(spec[g.length]??0)+1;
 if(g.length===1)continue;
 const a=g[0], A=trace(a,8);
 if(ex.includes(a)){
  // This loop is a check of the explicit formulas, not their induction proof.
  for(let t=0;t<=128;t++){const f=formulas(a,t),h=formulas(a,t+1);
   for(let x=-t-2;x<=t+2;x++)
    for(const r of g)if(((r>>(4*f(x-1)+2*f(x)+f(x+1)))&1)!==h(x))throw Error("formula");
  }
 }else{
  const T=[14,84].includes(a)?1:0,M=mask(A,T);
  for(const r of g){
   if((r^a)&M)throw Error("forbidden rule bit");
   for(let x=0;x<32;x++){
    let w=[x>>2,(x>>1)&7,x&7];
    if(w.every(y=>(M>>y)&1)){
     let v=w.reduce((y,z)=>2*y+((r>>z)&1),0);
     if(!((M>>v)&1))throw Error("not invariant");
    }
   }
  }local++;
 }
}
const reflect=r=>{let a=0;for(let x=0;x<8;x++)a|=(1&(r>>(((x&1)<<2)|(x&2)|((x>>2)&1))))<<x;return a;};
if([0,1,2,3,4].map(classes).map(x=>x.length).join()!=="1,16,112,136,143"||
   [1,2,4,8,16].map(x=>spec[x]).join()!=="118,13,4,4,4"||local!==18||
   cs.filter(g=>g.includes(reflect(g[0]))).length!==35)throw Error("census");
```

The result uses the public singleton and forward comparisons. It does not settle Rule 30 center aperiodicity. It identifies exactly which distinct elementary truth tables provide genuinely distinct singleton-orbit controls.

[Companion observer result](https://github.com/eliottcassidy2000/math/blob/e4a8e8fb6616c72312b473c3f6e2fc5dc7a1a7eb/research/gauss-elementary-singleton-orbits-minimum-cell-panels.md): 15 fixed or 8 adaptive early cells suffice, both optimal.
