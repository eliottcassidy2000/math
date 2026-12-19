# One trusted span bit replaces the full span in the Gilbreath frontier read

[The two-erasure cutoff](https://github.com/eliottcassidy2000/math/blob/fa8dd9c9715d3476ec9ea80924b4ebfba791b6c6/research/heraclitus-gilbreath-third-row-erasure-stability.md) uses the 19-wheel and the exact total span 292. In fact **one trusted bit** suffices: ask if the total span is at least 292. If the only allowed span report is a residue, its smallest modulus is **3**. This is conditional on the specific cap-ten oriented third row, not on a hot apex alone.

## Trusted measurement

Enumerate the words whose third rows differ from the nominated row in at most two addresses. Each is a candidate for precisely those erasure sets that contain its disagreement set. At the 19-wheel there are nine words; seven have span 292, and the two others have span 288 and differ only at row address 42. All nine pass the entire wheel. Consequently threshold 292 exactly reproduces the trusted exact-span test for **each** pair of erased cells, including the three ambiguity pairs that exact span cannot repair. No span report fails already at the single erasure of 42. Modulo 2 the two spans coincide; modulo 3 they separate.

For a smaller wheel the minimum modulus that reproduces its own exact-span filter is:

| Last prime | Modulus for raw span | Modulus for half-span |
|---:|---:|---:|
| 7 or 11 | 9 | 8 |
| 13 or 17 | 5 | 4 |
| 19 or more | 3 | 3 |

A modulus works iff it divides none of the nonzero span differences of plausible candidates. At 17 the extra span-292 tapes survive regardless of the extra precision, so no span-only measurement at that smaller wheel reproduces the 19-wheel answer.

## What changes when the span read can be wrong

[Three extra positions](https://github.com/eliottcassidy2000/math/blob/6bac7dd43361ecc747e99228e55d1b66abe2d8b3/research/shannon-gilbreath-frontier-one-wrong-read-three-checks.md) are sufficient when the span is trusted. Now allow one wrong answer among the entire row, the span bit, and the extra positions, with each physical position read at most once. The span bit plus **four** more positions is necessary and sufficient. Exactly three such smallest banks exist: reference offsets 60, 282, 292, and one of 88, 96, 100. Offsets name position indices of the reference tape, not coordinates known in advance. For the 288 aliases, each differs from a corresponding target in just one row entry and the terminal position. Without an additional span bit no bank of distinct positions can achieve distance three, even if all positions are read. With it, each alias forces the endpoint position. The same-span rivals force offset 60, offset 282, and one of 88/96/100 independently. The five extra reports total count the threshold and endpoint separately, so this result assumes at most one erroneous **report**; it does not cover one bad underlying endpoint measurement poisoning both reports.

## Replay

The four-letter local table evaluates D³, using all prefixes within two disagreements. Half-spans are used in the computation. A word with a third disagreement is irrelevant to any two-erasure question or cross-class distance at most two. The algorithm prunes at 3/5/7 during extension and computes the first later rejecting wheel on completed tapes.

```js
function inverse(){
 const H=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292].map(x=>x/2);
 const d=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));const W=d(d(d(H.slice(1).map((x,i)=>x-H[i]))));
 const table=[];for(let a=0;a<625;a++){let q=a,v=[];for(let i=0;i<4;i++){v.unshift(1+q%5);q=Math.floor(q/5);}table[a]=d(d(d(v)))[0];}
 const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47],found=[],z=[0];let nodes=0;
 function dfs(k,l,s,m3,m5,m7,bad){
  nodes++;if(k===46){let fail=P.slice(3).find(p=>new Set(z.map(x=>x%p)).size===p)??Infinity;found.push({s,bad:[...bad],fail:fail===Infinity?99:fail,z:[...z]});return;}
  for(let a=0;a<5;a++){
   const n=s+a+1,r3=m3|1<<(n%3),r5=m5|1<<(n%5),r7=m7|1<<(n%7);
   if(r3===7||r5===31||r7===127)continue;
   const j=l*5+a,err=k>=3&&table[j]!==W[k-3];if(err&&bad.length===2)continue;
   z.push(n);if(err)bad.push(k-3);
   dfs(k+1,j%125,n,r3,r5,r7,bad);
   if(err)bad.pop();z.pop();
  }
 }
 dfs(0,0,0,1,1,1,[]);return {nodes,found};
}
const {nodes,found}=inverse();
if(nodes!==5436||found.length!==45)throw Error("census");
for(const [p,raw,half] of [[7,9,8],[11,9,8],[13,5,4],[17,5,4],[19,3,3],[47,3,3]]){
 const G=found.filter(t=>t.fail>p&&t.s!==146);
 for(const [factor,expect] of [[1,half],[2,raw]]){
  let m=1;while(G.some(t=>factor*(t.s-146)%m===0))m++;
  if(m!==expect)throw Error("modulus");
 }
}
const F=found.filter(t=>t.fail>19),targets=F.filter(t=>t.bad.length===0), rivals=F.filter(t=>t.bad.length>0);
if(F.length!==9||targets.length!==2||F.filter(t=>t.s!==146).some(t=>t.s!==144||t.bad.join()!=="42")||
   found.filter(t=>t.fail>17&&t.s===146).length!==9||F.filter(t=>t.s===146).length!==7||F.some(t=>t.fail!==99))throw Error("wheel");
const V=Array.from({length:46},(_,i)=>i+1),banks=[];
const good=B=>rivals.every(v=>targets.every(t=>v.bad.length+Number(v.s>=146!== (t.s>=146))+B.filter(i=>v.z[i]!==t.z[i]).length>=3));
function scan(B,i){if(B.length===4){if(good(B))banks.push(B.map(j=>2*targets[0].z[j]));return;}
 for(let j=i;j<V.length;j++)scan(B.concat(V[j]),j+1);}
scan([],0);
if(JSON.stringify(banks)!=="[[60,88,282,292],[60,96,282,292],[60,100,282,292]]")throw Error("banks");
// A good three-position bank could be extended to at least 43 four-position banks, so none exists.
for(const v of rivals.filter(x=>x.s===144)){
 if(!targets.some(t=>v.bad.length+t.z.filter((x,i)=>x!==v.z[i]).length===2))throw Error("no-span obstruction");
}
```

No primality or occurrence of the frontier words is asserted, and this says nothing about the left wall anchored at 2.
