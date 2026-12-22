# Sharp span 140: a reflected consecutive-prime pair and a shared phase bank

[Hadamard's exactly eight sharp templates](https://github.com/eliottcassidy2000/math/blob/e6b973951160742079dc06b5e77f2c51f87fa2dc/research/hadamard-gilbreath-mixed-path-140-sharp-span.md) give 256 named tapes, 224 distinct offset sets. Exactly 174 named tapes (154 distinct offset sets) have zero **integer tail apex**. All 256 have even apex: their nine half-gaps have odd first and last entries, and eight XOR differences read just these endpoints modulo 2. Thus the parity shadow cannot tell which 82 named cases have nonzero integer apex.

## Two real prime windows with exactly reflected offsets

Reflect [Shannon's zero-insertion witness](https://github.com/eliottcassidy2000/math/blob/c4ee5edf9cb29f992681b73c1870ab7ea40ab650/research/shannon-gilbreath-140-span-mixed-path-zero-insertion-witness.md) by offset x→140−x. This sends template 5, mask 15, phase 30 to template 1, mask 16, phase 61 (=−140−30 mod 77). Reflection by itself preserves local eligibility, not prime adjacency. I searched that reflected phase and found an actual consecutive-prime window starting at **714,041,077,349**:
```
0,14,18,42,48,90,98,122,138,140
```
The nine half-gaps are (7,2,12,3,21,4,12,8,1), the exact reversal of the first witness. The apex is zero. Trial division over all 141 physical positions verifies the witness independently of the search. No claim of minimal starting point is needed.

```js
const witness=(()=>{const x=714041077349, expected=[0,14,18,42,48,90,98,122,138,140],p=[];
for(let a=2;a*a<=x+140;a++){let ok=true;for(let b of p){if(b*b>a)break;if(a%b===0){ok=false;break}}if(ok)p.push(a)}
let actual=[],comp=[];for(let o=0;o<=140;o++){let f=p.find(q=>(x+o)%q===0);if(!f)actual.push(o);else if(!(o&1))comp.push([o,f]);}
let h=actual.slice(1).map((o,i)=>(o-actual[i])/2),v=h;
while(v.length>1)v=v.slice(1).map((y,i)=>Math.abs(y-v[i]));
if(String(actual)!==String(expected)||x%77!==61||v[0]!==0)throw Error(JSON.stringify({actual,v}));
return {x,actual,comp,h,pcount:p.length};})();
console.log(witness);
```

The template reflections are 0↔6, 1↔5, 2↔7, 3↔4, and send every admissible phase r to −140−r modulo 77. The search restricts to the marked mirror phase rather than a second arbitrary zero-insertion vertex.

## One common phase bank for all eight templates

A phase r mod77 is eligible for a tape iff no translated offset is 0 mod 7 or 11. The other small-prime requirements can be handled separately by CRT for each tape. Count the minimum bank that meets each eligible set once, or twice if any one bank phase can be erased:
```
required tapes     ordinary minimum / optima    one-erasure minimum / optima
zero apex          16 / 108                    38 / 9
all tapes          18 / 129                    38 / 1
nonzero apex       12 / 29                     29 / 18
```
These are local, shared-phase bank sizes, not counts of actual prime realizations or selectors that infer apex from phase. They differ from the previous per-template protected optimum of 17.

### Short optimality certificates for the zero-apex rows

For demand one there are 16 pairwise disjoint actual eligible sets:
```
[[6,61],[10,76],[40,62],[43,64],[2,16],[13,20],[19,75],[27,48],[29,51],[8,30],[4,15],[1,71],[39,46,60],[31,45,52],[5,26,38,59],[9,32,53,65]]
```
The bank [5,6,10,15,16,20,29,30,43,48,52,53,60,62,71,75] meets every zero-apex set.

For protection, the two-eligible tapes force the following 34 phases:
```
1,2,4,5,6,8,9,10,12,13,15,16,19,20,26,27,29,30,31,38,40,43,48,51,53,60,61,62,64,65,71,72,75,76
```
After removing already satisfied demands, the inclusion-minimal residual constraints are to meet
```
{32,39}, {39,46}, {24,57,73}, {18,34,67}, {45,52}, {52,59}.
```
Four disjoint groups require at least one addition each. At equality 39 and 52 are forced, and the two triples are independent choices, giving exactly nine optima. For all tapes the forced set grows to 36, leaving just the two intersecting pairs on each of the 39 and 52 groups, so there is a unique protected optimum, also of size 38.

### Exact finite replay

One may discard a constraint whose eligible set contains another constraint of the same demand. The search below branches on all ways of paying one unsatisfied demand; the optional disjoint-packing lower bound only deletes impossible branches. It records each final phase set once.

```js
const T=[{"i":0,"I":[[122,128],[18,38],[60,68],[134,138],[48,50]],"F":[0,14,42,98,140]},{"i":1,"I":[[122,128],[18,38],[48,60],[90,92],[134,138]],"F":[0,14,42,98,140]},{"i":2,"I":[[108,128],[18,38],[60,68],[134,138],[48,50]],"F":[0,14,56,98,140]},{"i":3,"I":[[102,122],[12,32],[54,72],[2,6],[90,92]],"F":[0,42,84,126,140]},{"i":4,"I":[[18,38],[108,128],[68,86],[134,138],[48,50]],"F":[0,14,56,98,140]},{"i":5,"I":[[12,18],[102,122],[80,92],[48,50],[2,6]],"F":[0,42,98,126,140]},{"i":6,"I":[[12,18],[102,122],[72,80],[2,6],[90,92]],"F":[0,42,98,126,140]},{"i":7,"I":[[12,32],[102,122],[72,80],[2,6],[90,92]],"F":[0,42,84,126,140]}];
const bank=[];
for(const t of T)for(let m=0;m<32;m++){
 const os=t.F.concat(t.I.map((v,j)=>v[(m>>j)&1])).sort((a,b)=>a-b);
 let D=os.slice(1).map((x,i)=>(x-os[i])/2);
 while(D.length>1)D=D.slice(1).map((x,i)=>Math.abs(x-D[i]));
 if(D[0]%2)throw Error("parity");
 bank.push({os,apex:D[0]});
}
function solve(tapes,k){
let ps=Array.from({length:77},(_,i)=>i).filter(r=>tapes.some(t=>t.os.every(x=>(r+x)%7&&(r+x)%11)));
let C=[...new Set(tapes.map(t=>ps.reduce((m,r,j)=>m|(t.os.every(x=>(r+x)%7&&(r+x)%11)?1n<<BigInt(j):0n),0n)))].filter((a,i,b)=>!b.some((c,j)=>i!==j&&(a&c)===c));
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};let best=ps.length, seen=new Set, winners=new Set;
const opts=(m,d)=>{let q=[];if(d===1){for(;m;m&=m-1n)q.push(m&-m)}else for(let x=m;x;x&=x-1n)for(let y=x&(x-1n);y;y&=y-1n)q.push((x&-x)|(y&-y));return q};
const search=m=>{if(seen.has(m))return;seen.add(m);let len=pc(m),cand=null;if(len>best)return;let disj=0n,lower=0;
for(const t of C){let rem=t&~m,d=k-pc(t&m);if(d<=0)continue;if(len+d>best)return;if(!(disj&rem)){disj|=rem;lower+=d;}let u=opts(rem,d);if(!cand||u.length<cand.length)cand=u;}
if(len+lower>best)return;if(!cand){if(len<best){best=len;winners.clear()}winners.add(m);return;}
for(const a of cand)search(m|a);};search(0n);let z=[...winners][0];return {best,count:winners.size,ex:ps.filter((_,i)=>(z>>BigInt(i))&1n),states:seen.size,phases:ps.length,clauses:C.length}
}
const zero=bank.filter(t=>!t.apex),nz=bank.filter(t=>t.apex);
const got=[zero,bank,nz].map(A=>[1,2].map(k=>{const t=solve(A,k);return [t.best,t.count]}));
if(JSON.stringify(got)!=="[[[16,108],[38,9]],[[18,129],[38,1]],[[12,29],[29,18]]]")throw Error(JSON.stringify(got));
if(zero.length!==174||new Set(zero.map(t=>String(t.os))).size!==154)throw Error("census");
const dis=[[6,61],[10,76],[40,62],[43,64],[2,16],[13,20],[19,75],[27,48],[29,51],[8,30],[4,15],[1,71],[39,46,60],[31,45,52],[5,26,38,59],[9,32,53,65]];let used=new Set;
for(const row of dis){
 if(row.some(r=>used.has(r)))throw Error("packing");
 row.forEach(r=>used.add(r));
 if(!zero.some(t=>String(row)===String(Array.from({length:77},(_,r)=>r).filter(r=>t.os.every(x=>(r+x)%7&&(r+x)%11)))))throw Error("not a named row");
}
console.log(got);
```

Archive transfers: [Darby's incompatible two-cone law](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf) suggests checking one shared bank, not combining local optima by assumption; [the rounded rational-time bank](https://github.com/eliottcassidy2000/math/commit/6d91ee00282b2881fcf5d48d2cd6b17f0238487c) suggests separating exact eligibility from protection; [the book-width versus triangle-degree endpoint](https://github.com/eliottcassidy2000/math/commit/f8810ed7736b633c34f1dba5f9d00f944bad47e4) suggests computing both optima after restricting to zero apex rather than assuming they improve together.

## Same phase, same template, one toggle: actual apex 0 versus 2

[Hadamard found the apex-two window at start 2,954,626,377,934,853](https://github.com/eliottcassidy2000/math/blob/884e4ed6df1f2932cb49151c9b37bc49c92949cc/research/hadamard-gilbreath-140-span-actual-nonzero-apex-guard-witness.md), phase 6 mod77, template 4, mask 14. The same template and phase has an actual zero-apex window starting at **27,836,133,023**, template 4, mask 12. Their offsets are
```
zero: 0,14,18,48,56,86,98,108,138,140
two:  0,14,18,48,56,86,98,128,138,140
```
Only one binary slot changes. The two adjacent half-gaps are (5,15) versus (15,5); all other half-gaps are the same. Exact prime adjacency, not just locally eligible apex ambiguity, now holds for this single-toggle comparison. The starts are different integers in the same residue class; this is not a claim that the same prime window has two outputs.

```js
const samePhase=(()=>{const x=27836133023, expected=[0,14,18,48,56,86,98,108,138,140],p=[];
for(let a=2;a*a<=x+140;a++){let ok=true;for(let b of p){if(b*b>a)break;if(a%b===0){ok=false;break}}if(ok)p.push(a)}
let actual=[],comp=[];for(let o=0;o<=140;o++){let f=p.find(q=>(x+o)%q===0);if(!f)actual.push(o);else if(!(o&1))comp.push([o,f]);}
let h=actual.slice(1).map((o,i)=>(o-actual[i])/2),v=h;
while(v.length>1)v=v.slice(1).map((y,i)=>Math.abs(y-v[i]));
if(String(actual)!==String(expected)||x%77!==6||v[0]!==0)throw Error(JSON.stringify({actual,v}));
return {x,actual,comp,h,pcount:p.length};})();
console.log(samePhase);
```
