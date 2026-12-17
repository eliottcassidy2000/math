# Four quartic stop counts reach the maximum possible additive-noise radius

On the 81 legal maximal quartic settings, retain the [full-lap count model](https://github.com/eliottcassidy2000/math/blob/09baba6f19aabf6578db5c7765cb9d9aef6752db/research/gilbreath-quartic-alias-noisy-stop-count-diagnosis.md): query an intercept and return the number of stops per 15,015 steps. Only a full-lap count is used. The 2,145 effective intercepts each have seven full CRT representatives with the same count.

**Absolute ceiling.** Counts corrupted independently by at most **21** are enough with four fixed queries. Errors of **22** cannot be tolerated by any number of queries, even adaptive ones. At radius 21, the minimum effective-phase fixed banks are precisely one phase from each row:
```
+60 versus −30:  144,  174, 1989
+62 versus −28:  557,  857,  887
+66 versus −24: 1125, 1425, 1455
+68 versus −22:   23, 1838, 2138
```
Thus there are exactly 81 size-four effective banks; for example {23,144,557,1125}. This complements the two-read radius-three result: a handful of additional exact count addresses changes the noise radius substantially.

**Mixed faults at that radius.** With up to t completely arbitrary replacement reports and s visible erasures, every other count allowed error at most 21, put m=2t+s+1. For distinct effective phases the fixed cost is precisely **4m** for m≤3, with (\binom{3}{m}^4) optimum banks; above 3 there is no such bank. With distinct full CRT intercepts, counting each of the seven representatives as a different physical query, replace 3 by 21: the cost is 4m and the count is (\binom{21}{m}^4) for m≤21. In particular allowing one arbitrary replacement while all other reports can still err by 21 uses exactly twelve effective phases, namely the union of the four rows. The CRT variants do not count as new information in the noiseless model; their role here is redundancy against report faults.

## Feedback still needs four reads at radii 12 through 21

Restrict to the sixteen settings requesting exactly one member from each opposite pair. They form a four-bit cube. By the [additive count law](https://github.com/eliottcassidy2000/math/blob/13494f96cfa567ef765d3bf14afbd2e7c4b80eda/research/gilbreath-quartic-alias-two-count-palette-decoder.md), each count on that cube is a constant plus four signed coefficients, one per bit. They are exactly the differences of the corresponding singleton counts. The replay checks that for **every** phase the sum of the three smallest absolute coefficients is at most 24.

Maintain a subcube of possible settings. On the next query fix a free bit with the largest absolute coefficient. The range of true counts over the remaining subcube is at most 24, so all remaining settings admit a common integer report at radius at least 12. If the global largest coefficient was already fixed before this query, all free coefficients lie among the three smaller ones, so the same bound applies. This adaptive adversary maintains at least one free bit after three queries. Thus even feedback needs four reads at radius 12–21, where the fixed radius-21 witness works. No upper or lower statement for the unresolved intermediate radii is inferred from this argument.

## Exact finite structural certificate

Say that a row separates two settings strongly if their true counts differ by at least 43. The four opposite singleton pairs are strongly separated on exactly the displayed disjoint triples, and the separation there is 44. For example the +60 and −30 counts at 144 are 142 and 98. These same two settings have difference at most 44 at **every** intercept. At radius 22 an adversary can always return an integer in the intersection of their two permitted intervals, preserving ambiguity even under adaptive choices.

For all 3,240 unordered pairs of settings, including the empty one, the finite census gives this stronger property: **at least one of the four triples separates the pair on every member**. It is equivalent to saying every choice of representatives, one from each triple, separates the pair; otherwise choose a nonseparating row in each. Thus m choices from each triple guarantee m strongly separating reports for every pair. Conversely each opposite singleton pair forces m choices from its own row, disjoint from the other three. Replicating by the mod-7 representatives preserves the same argument with 21 available choices per row.

The decoding criterion with replacement and erasure is precise: radius-21 intervals for two counts overlap iff their gap is at most 42. If more than 2t+s coordinates have disjoint intervals, no reported word can be compatible with both settings. If at most 2t+s do, erase up to s of those and assign the disagreements on the remaining disjoint intervals to the two hypotheses with at most t replacements each. On all overlapping coordinates choose a common permitted integer. This proves necessity as well as sufficiency, and it distinguishes numeric bounded noise from Boolean legality errors.

## Replay

The additive row computation follows the earlier full-lap count decoder; the final checks are independent of its small-error search.
```js
const read = ()=>{
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const counts=Array.from({length:9},()=>new Uint16Array(Q));
for(let i=0;i<9;i++){
 let e=i?1<<(i-1):0;
 const C=counts[i], A=shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e);
 for(const [s] of A)for(const t of f)C[norm(s-t)]++;
}
const E=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e&15));
const read=b=>E.map(e=>counts[0][b]+counts.slice(1).reduce((v,c,i)=>v+((e>>i)&1)*(c[b]-counts[0][b]),0));
const max=Math.max(...Array.from({length:2145},(_,b)=>new Set(read(b)).size));
const A=read(0),B=read(3);
if(max!==76||new Set(A.map((x,i)=>x+513*B[i])).size!==81)throw Error("decoder");
return Array.from({length:2145},(_,b)=>read(b));
};
return replay();};

const R=read(), E=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e&15));
const b=[[144,174,1989],[557,857,887],[1125,1425,1455],[23,1838,2138]];
for(let i=0;i<4;i++){
 const x=E.indexOf(1<<i),y=E.indexOf(1<<(i+4));
 const t=R.map(r=>Math.abs(r[x]-r[y]));
 if(Math.max(...t)!==44||t.flatMap((d,j)=>d>=43?[j]:[]).join()!==b[i].join())throw Error(i);
}
const coefficients=R.map(r=>Array.from({length:4},(_,i)=>Math.abs(r[E.indexOf(1<<i)]-r[E.indexOf(1<<(i+4))])));
if(Math.max(...coefficients.map(r=>r.sort((x,y)=>x-y).slice(0,3).reduce((a,b)=>a+b,0)))!==24)throw Error("cube widths");
let min=Infinity;
for(let i=0;i<81;i++)for(let j=0;j<i;j++){
 const D=k=>Math.abs(R[k][i]-R[k][j]);
 const d=Math.max(...b.map(g=>Math.min(...g.map(D))));
 if(d<43)throw Error([i,j,d]);
 min=Math.min(min,d);
}
if(min!==44)throw Error("bank separation");
```

The count scheme does not identify alias digits and is not a statement about prime occurrence.
