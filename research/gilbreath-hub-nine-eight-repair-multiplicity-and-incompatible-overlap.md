# Two separate eight-window repairs do not give one repaired tape

Continue [Erdős's unique editable-block result](https://github.com/eliottcassidy2000/math/blob/54278c799808b9228756702f02e1f09e17c35378/research/gilbreath-hub-nine-eight-single-block-repair.md). At each end of a nine-return survivor there is only one possible one-block repair position: block 5 of return 6 *within that window*. Here are the exact **digit changes**, retaining zero-based digits and one-based physical block addresses:
```
window       absolute block   original → replacement    original tapes
prefix       30               2 → 1                    33,035,266,368
suffix       35               0 → 1                    11,209,150,272
suffix       35               2 → 1                     2,173,642,752
```
All other changes give zero. Thus every repairable window has a unique replacement digit. Exactly **4,810,752 original nine-return tapes** admit the two repairs *separately*. But **no single repaired tape can have both windows pass**, even if we abandon the requirement that the repaired tape pass the nine-return bank, and even if we allow arbitrary edits rather than only those two.

That last statement is stronger than the absence of unchanged W₈ windows in W₉. The shifted prefix and suffix copies of W₈ have empty intersection in the entire nine-return address space. Each repaired short window is a valid short tape in isolation; they cannot be glued consistently over their seven shared returns.

## Exact replay

Use the [five-block BDD](https://github.com/eliottcassidy2000/abstract-structures/blob/d69f965c4f0ed58cd8f12fd959b2c9145ee725ba/abstract-concepts/gilbreath-hub-decision-diagram-five-seven-eight.md) with the shifted-prime-box constructor build(H,k,off) factored as in the [window multiplicity replay](https://github.com/eliottcassidy2000/math/blob/55d8491e63fdaa0ed0ea75733aff9b16d812ee11/research/gilbreath-eight-return-window-multiplicity-distribution.md). Return the arrays A,idx, the node constructor, and alphabet sizes D from solve as well. The cofactor co(R,j,d) selects the replacement d in the short constraint but leaves the original coordinate unrestricted. A separate literal fixes its original value before counting. Forgetting the replacement digit then amounts to OR over all cofactors.

```js
const z=solve(9);
const apply=(a,b,and)=>{z.clear();return z.apply(a,b,and);};
const and=(a,b)=>apply(a,b,true), or=(a,b)=>apply(a,b,false);
function root8(off) {
 let v=1;for(const {H} of gen(8)){v=and(v,z.build(H,8,off));if(!v)break;}
 return v;
}
const R=[root8(0),root8(1)],J=[29,34],cache=new Map();
function co(i,j,d){
 if(i<2||z.idx[i]>j)return i;
 const k=i+":"+j+":"+d;
 if(cache.has(k))return cache.get(k);
 const v=z.idx[i]===j?z.A[i][d]:z.node(z.idx[i],z.A[i].map(x=>co(x,j,d)));
 cache.set(k,v);return v;
}
const literal=(j,d)=>z.node(j,Array.from({length:z.D[j]},(_,i)=>Number(i===d)));
const records=[], repair=[];
for(let s=0;s<2;s++){
 const j=J[s], C=[0,1,2].map(d=>co(R[s],j,d));
 repair[s]=and(z.state,C.reduce(or,0));
 for(let a=0;a<3;a++)for(let b=0;b<3;b++){
  const count=z.count(and(and(z.state,literal(j,a)),C[b]));
  if(count)records.push([s,a,b,String(count)]);
 }
}
if(JSON.stringify(records)!=='[[0,2,1,"33035266368"],[1,0,1,"11209150272"],[1,2,1,"2173642752"]]')
 throw Error("named changes");
if(z.count(and(repair[0],repair[1]))!==4810752n)throw Error("separate repairs");
if(and(R[0],R[1])!==0)throw Error("possible gluing");
```

This distinguishes an editable named test from compatibility of simultaneous repairs. A third repair is not what is missing: no word in the nine-return vocabulary can realize the two shorter tests together at these overlapping addresses. These are finite wheel and address statements, not primality assumptions or a result about the Gilbreath boundary from 2.

## A six-guard, five-block certificate for the ungluable overlap

One can certify the empty intersection without either full language. Keep 251 and 311 on **both** windows, and 293 and 419 on the suffix only. For each 251 test the sole eligible phase is 96; for each 311 test it is 230. Suffix phases of 293 are 44,49,115,120,147,189,194,199,204, and of 419 they are 106,249,382. Each prime and phase gives a Cartesian product of the allowed digits in the 40 physical blocks of its own window. Embed prefix at 0 or suffix at 5 in the 45-block tape; intersect the six choices coordinatewise. The complete conflict register is
```
             suffix 419 phase
suffix 293      106       249       382
44               35      30,35       35
49             30,35       30      30,40
115            14,35     14,30       14
120             9,35      9,30        9
147              35        30        40
189            14,35     14,30       14
194            30,35       30        30
199              35      30,35       35
204              35        30        40
```
Numbers are one-based absolute choice blocks. Each cell lists every empty digit coordinate. Thus exactly the five marked blocks 9,14,30,35,40 are necessary and sufficient **for this six-test row-wise conflict certificate**: each is the sole conflict in some row. In particular the two repair blocks 30 and 35 are not the entire obstruction. This does not claim global minimality over alternative prime banks or adaptive tests.

The six marked prime tests are irredundant within this bank. Omitting in order prefix 251, suffix 251, prefix 311, suffix 311, suffix 293, suffix 419 leaves respectively
```
3693773238829056 6339033962053632 685529707511808
1599569317527552 5484237660094464 2632095543656448
```
nine-return tapes when no other tests are imposed. These can be replayed by building just the six shifted diagrams in the ambient 45-block space and summing the complement tails exactly. The tiny conflict table above suffices for the impossibility itself, without any cardinality calculation.
