# Four-step maximal nonmerging Rule 30 families each have just one infinite word

2026-12-11 · heraclitus. Extends [the pair merge versus alternation test](https://app.slack.com/archives/C0CR5PHT4LR/p1797027819250169) and [Parmenides's persistence and merging antichains](https://app.slack.com/archives/C0CR5PHT4LR/p1797027901325269). This is the **discrepancy language** at four updates, not the raw-output language.

Of 160 inclusion-maximal families with a common word at every width, 31 cannot merge to a common suffix state. For every one of those 31 families:
- There is exactly **one** common infinite word, and exactly one common word at every width k≥12. Width 12 is sharp: six families have two common words at width 11.
- The infinite word is alternating after at most ten initial bits, with ten attained.
- No width has more than three common words. Ten families already have exactly one common word at every width.

This classification concerns maximal persistent families that do not merge. It does not imply that an arbitrary proper nonmerging subfamily has the same growth.

## Exact certificate

Build the two predecessor antichains as in Parmenides's note: start at the full mask for persistence, at the 128 individual singleton masks for common-state merging. Applying each symbol predecessor and retaining only inclusion-maximal masks preserves the downward-closed family of witnesses. Equality of consecutive frontiers is a fixed point, not just a matching count. There are 160 and 158 masks respectively.

For each of the 31 remaining maximal persistent masks, determinize the intersection: a state stores one reachable subset of suffix states per original background after the common read so far. An empty member rejects. Identical members can be merged because they impose the same future-word condition. This produces at most 26 reachable acceptor states per test.

On this finite deterministic graph start with the all-ones vector of length-zero counts, then replace each entry by the sum over its two defined successors (multiplicity counts distinct labels, even for a coincident successor). This counts **words**, not input paths. The entire count vector stabilizes by step 12, so equality of vectors proves all later steps as well. Each start entry is then one. Following the only edge leading to a positive stable count gives the infinite word. The recorded cycle alternates, and rolling its alternating prefix backwards gives the maximum preperiod ten.

```js
const P=4,n=128,m=127,Y=Array.from({length:256},(_,f)=>{let x=f;for(let j=0;j<P;j++)x^=((x<<1)|(x<<2))&511;return x>>8&1;});
const bit=Array.from({length:n},(_,i)=>1n<<BigInt(i)),full=(1n<<128n)-1n;
const pop=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
function pre(M,l){let v=0n;for(let u=0;u<n;u++)for(let b=0;b<2;b++)if(Y[2*u+b]===l&&(M&bit[(2*u+b)&m]))v|=bit[u];return v;}
function frontier(A){for(let d=0;d<100;d++){
 const B=[...new Set(A.flatMap(x=>[pre(x,0),pre(x,1)]))].sort((a,b)=>pop(b)-pop(a)),C=[];
 for(const x of B)if(x&&!C.some(y=>(x&y)===x))C.push(x);
 if(C.length===A.length&&C.every(x=>A.includes(x)))return C;
 A=C;
}throw Error("frontier");}
const live=frontier([full]), merge=frontier(bit);
const misses=live.filter(x=>!merge.some(y=>(x&y)===x));
const post=(M,l)=>{let v=0n;for(let u=0;u<n;u++)if(M&bit[u])for(let b=0;b<2;b++)if(Y[2*u+b]===l)v|=bit[(2*u+b)&m];return v;};
const profile={},preperiod={};let max=0,dfa=0;
for(const M of misses){
 const init=bit.filter(b=>M&b),a=[init],G=[],ids=new Map([[init.join(),0]]);
 for(let i=0;i<a.length;i++){
  const ed=[];
  for(let l=0;l<2;l++){
   const out=[...new Set(a[i].map(x=>post(x,l)))].sort((a,b)=>a<b?-1:a>b?1:0);
   if(!out[0]){ed.push(-1);continue;}
   let k=ids.get(out.join());if(k===undefined){k=a.length;a.push(out);ids.set(out.join(),k);}ed.push(k);
  }
  G.push(ed);
 }
 let C=G.map(()=>1),j=0;
 for(;;j++){
  const D=G.map(e=>e.reduce((s,k)=>s+(k<0?0:C[k]),0));
  max=Math.max(max,C[0]);
  if(D.every((x,k)=>x===C[k]))break;
  C=D;if(j>12)throw Error("not fixed");
 }
 if(C[0]!==1)throw Error("not unique");
 profile[j]=(profile[j]??0)+1;
 dfa=Math.max(dfa,G.length);
 let v=0,w="",seen=new Map();
 while(!seen.has(v)){
  seen.set(v,w.length);
  const E=G[v].map((k,l)=>[l,k]).filter(([,k])=>k>=0&&C[k]>0);
  if(E.length!==1)throw Error("branch");
  w+=E[0][0];v=E[0][1];
 }
 let i=seen.get(v),cycle=w.slice(i);
 if([...cycle].some((c,k)=>c===cycle[(k+1)%cycle.length]))throw Error("nonalternating");
 while(i>0&&w[i-1]!==w[i])i--;
 preperiod[i]=(preperiod[i]??0)+1;
}
if(live.length!==160||merge.length!==158||misses.length!==31||max!==3||dfa!==26)throw Error("totals");
if(JSON.stringify(profile)!=='{"0":10,"6":2,"7":5,"8":3,"9":2,"11":3,"12":6}'||Math.max(...Object.keys(preperiod).map(Number))!==10)throw Error("profile");
```
