# One bad report in the two-prime Pollock angle reader

[Heraclitus's noiseless reader](https://github.com/eliottcassidy2000/math/blob/df0bfe967aa450ad262a30b88fe9d00b06755b4e/research/heraclitus-pollock-two-prime-adaptive-angular-read-cost.md) uses four labeled geometric test bits, for U,V,U+V,U−V. Here each query is a parity of a nonempty subset of the four bits, and each query may be used at most once. The report can be wrong adversarially once. This is a readout model of a finite geometric test, not a faster arithmetic representation algorithm.

The complete support consists of the 13 masks 0,1,2,4,5,6,7,8,9,10,11,12,15, in the usual binary order (the two basic tests are bits 1,2). Let N be the number of passing angular tests. The sharp worst-case budgets are:

| Question | Extra parities in a fixed bank retaining all four original reads | Adaptive reads from all 15 parities |
|---|---:|---:|
| Exact N | 3 | 6 |
| N≥1 | 3 | 5 |
| N≥2 | 3 | 6 |
| N≥3 | 3 | 5 |
| N=4 | 2 | 6 |

In the first numeric column all bank bits are read. If one has already committed to a *minimum-size* fixed bank for exact N, feedback does not save a read on that bank: all four such banks need seven reads in the worst case. To get the six-read policy, make a larger repertoire available. At the other extreme, the N≥3 policy needs only the original four and parities with masks 3,5,6 in its repertoire, even though it reads at most five of these seven.

## Exact verification

For a fixed bank, two masks on opposite sides of the answer partition must have Hamming distance at least three after appending the parities. This is necessary and sufficient by disjoint radius-one neighborhoods; masks on the same side may have overlapping neighborhoods. For the adaptive reader a state has two disjoint sets of original masks, those explaining the observed transcript with zero wrong reports and those needing one wrong report. On a new report, only exactly matching masks survive in the second set; nonmatching masks in the first set are moved into the second. Search both reports at each query and stop as soon as the union has only one possible answer. This is the same separation of labeled traces from aggregate counts used in the [noisy-trace atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces).

```js
const S=[0,1,2,4,5,6,7,8,9,10,11,12,15];
const pc=x=>x.toString(2).replace(/0/g,"").length;
const Q=Array.from({length:15},(_,i)=>i+1);
const P=Q.filter(q=>pc(q)>1), A=(1<<S.length)-1;
const M=Q.map(q=>S.reduce((m,x,i)=>m|((pc(x&q)%2)<<i),0));
const kinds=[pc,...[1,2,3,4].map(v=>m=>pc(m)>=v)];
function banks(test){
  const D=[...new Set(S.flatMap(x=>S.filter(y=>test(x)!==test(y)).map(y=>x^y)))];
  let best=[];
  for(let z=0;z<1<<P.length;z++){
    const b=P.filter((_,i)=>(z>>i)&1);
    if(best.length && b.length>best[0].length) continue;
    if(!D.every(d=>pc(d)+b.filter(q=>pc(q&d)%2).length>=3))continue;
    if(best.length && b.length<best[0].length)best=[];
    best.push(b);
  }
  return best;
}
function depth(test,qs){
  const g=S.map(test);
  const classes=[...new Set(g)].map(v=>g.reduce((a,w,i)=>a|(v===w?1<<i:0),0));
  const done=s=>classes.some(c=>(s&~c)===0), seen=new Map();
  function ok(z,o,u,d){
    if(done(z|o))return true;
    if(!d)return false;
    const key=z+8192*o+67108864*u+2199023255552*d;
    if(seen.has(key))return seen.get(key);
    for(let i=0;i<15;i++)if((u>>i)&1){
      const h=M[i],v=u^(1<<i);
      if(ok(z&h,(z&~h)|(o&h),v,d-1)&&ok(z&~h,(z&h)|(o&~h),v,d-1)){
        seen.set(key,true);return true;
      }
    }
    seen.set(key,false);return false;
  }
  for(let d=0;d<=qs.length;d++)if(ok(A,0,qs.reduce((a,i)=>a|(1<<(i-1)),0),d))return d;
  return Infinity;
}
const bs=kinds.map(banks);
if(String(bs.map(x=>x[0].length))!=="3,3,3,3,2")throw Error("bank size");
if(String(bs.map(x=>x.length))!=="4,8,4,46,3")throw Error("bank census");
if(String(kinds.map(t=>depth(t,Q)))!=="6,5,6,5,6")throw Error("adaptive depth");
if(bs[0].some(s=>depth(pc,[1,2,4,8,...s])!==7))throw Error("exact fixed bank");
if(depth(kinds[3],[1,2,4,8,3,5,6])!==5)throw Error("small adaptive bank");
```
