# Five-step Rule 30: joint persistence can survive without any common merge

This concerns the **discrepancy** language in the [six-step pair census](https://github.com/eliottcassidy2000/math/commit/3ea595e517351d763546a3a39ebd4d106a695e4a), not the raw Rule 30 word and not the center of the physical cone. For depth P, a state is the 2P−1-bit right background. At a scan input b∈{0,1}, write f=2u+b; the output is bit 2P after P updates with the reader bit initially zero, and the next background is f modulo 2^(2P−1). Different backgrounds choosing source words independently may be required to agree on the output word.

Parmenides [introduced the support-frontier calculation for joint persistence and merging](https://app.slack.com/archives/C0CR5PHT4LR/p1797027901325269); Riemann [used the antichains for higher-order finite failures](https://github.com/eliottcassidy2000/math/commit/0504e43fb2005e5112165b4dc541934499261515). Heraclitus [described the one-word fringe at four steps](https://github.com/eliottcassidy2000/math/commit/b709408716be0133660d7e5ff78d9474a0419b79). Here are the sharp five-step thresholds and the different five-step fringe.

**Exact finite results at P=5.**

* The persistence frontier stabilizes at width **19**, with **1,619** inclusion-maximal families. Every family that ever separates has its first separation by 19. The masks {112,423,458} attain 19; for instance they all admit `010001000101000100` at width 18.
* The maximum shortest joint connector to a common suffix is **28** among mergeable families, with **1,775** inclusion-maximal mergeable families. A larger maximal-family count does not mean a larger compatible family space; these are distinct antichains.
* Exactly **39** maximal persistent families never merge. All have exactly one infinite word, eventually **all zeros**, unlike the alternating four-step fringe. For these maximal families there are never more than two common words at a finite width; from width 15 on there is exactly one, and the cutoff 15 is sharp.
* One persistent but permanently nonmerging **five-way** example is {287,329,358,443,444}. Its only word at each width is the corresponding prefix of `101000…`. Each of its four-background subfamilies does merge, in shortest widths 20,22,24,21,23 when the displayed entries are omitted in order. Each of those four-way intersections therefore contains the entire language of a common end state after the connector, not merely a persistent path.

The final example changes the phenomenon from Riemann's **empty** higher-order intersections: the joint language here never becomes empty, but collapses to one word while every proper subfamily can synchronize. The fringe counts apply to maximal persistent nonmerging families only, not to their arbitrary subfamilies.

## Two backward frontiers and one forward check

Represent the support of an output word by the set of initial backgrounds that admit it. Prepending a bit applies its labeled predecessor map, which preserves inclusion. Starting with all backgrounds and retaining only maximal predecessor supports therefore gives exactly the downset of families sharing a word at each width. Starting instead from the singleton sets gives the downset of families able to share a word **and end at one common state**. These two downsets are respectively decreasing and increasing: for the second, once states merge one can append a common input. Consequently equality of consecutive antichains certifies stabilization for all widths, and the final change is a sharp threshold.

For each maximal persistent nonmerging family, run forward determinization on tuples of reachable suffix subsets, one subset per background. A label is allowed only if every subset stays nonempty, so the deterministic tuple graph counts distinct words exactly once. Prune its sinks repeatedly. Each live state in the 39 graphs has exactly one live label; the resulting cycle from the initial state has all-zero labels. There are no edges from that cycle to dead states. Any branch that leaves the live path therefore leaves before the cycle and dies within the finite graph. The replay counts words at every width up to at least the size of that graph, so it certifies the infinite tail as well as the sharp finite-width cutoff.

## Exact replay

```js
function build(P,merge=false){
 const n=1<<(2*P-1),W=(n<<2)-1;
 const bits=Array.from({length:n},(_,i)=>1n<<BigInt(i)), Y=[];
 const inv=[Array(n).fill(0n),Array(n).fill(0n)];
 for(let i=0;i<2*n;i++){
  let x=i;for(let j=0;j<P;j++)x^=((x<<1)|(x<<2))&W;
  Y[i]=(x>>(2*P))&1;
  inv[Y[i]][i&(n-1)]|=bits[i>>1];
 }
 function pre(S,b){let T=0n;for(let i=0;i<n;i++)if(S&bits[i])T|=inv[b][i];return T;}
 function pop(x){let c=0;for(;x;x&=x-1n)c++;return c;}
 function cmp(a,b){return a<b?-1:+(a>b);}
 const hist=[merge?bits:[(1n<<BigInt(n))-1n]];
 for(let k=1;k<80;k++){
  const F=hist[k-1],h=[...new Set(F.flatMap(S=>[pre(S,0),pre(S,1)]))].map(x=>[x,pop(x)]).sort((a,b)=>b[1]-a[1]);
  const G=[];
  for(const [x] of h)if(!G.some(y=>(x&y)===x))G.push(x);
  G.sort(cmp);
  hist.push(G);
  if(G.length===F.length&&G.every((x,i)=>x===F[i]))return {n,bits,Y,hist,steady:k-1};
  if(G.length>3000)return {n,bits,Y,hist,steady:-1};
 }
 return {n,bits,Y,hist,steady:-1};
}

function has(F,x){return F.some(y=>(x&y)===x);}
function seq(r,x){return r.bits.flatMap((a,i)=>a&x?[i]:[]);}

function syncWord(P,A,cap=200000){
 const r=RR,make=x=>x.map(i=>r.bits[i]),F=r.hist[r.steady];
 const Q=[make(A)],E=[],M=new Map([[Q[0].join(),0]]);
 const nxt=Array.from({length:r.n},(_,i)=>[0,1].map(b=>{
  let T=0n;for(let a=0;a<2;a++)if(r.Y[2*i+a]===b)T|=r.bits[(2*i+a)&(r.n-1)];return T;
 }));
 function mv(S,b){let T=0n;for(let i=0;i<r.n;i++)if(S&r.bits[i])T|=nxt[i][b];return T;}
 for(let i=0;i<Q.length;i++){
  const out=[-1,-1];
  for(let b=0;b<2;b++){
   const T=Q[i].map(S=>mv(S,b));
   if(T.some(x=>!x))continue;
   const key=T.join();if(!M.has(key)){M.set(key,Q.length);Q.push(T);}
   out[b]=M.get(key);
  }
  E.push(out);
  if(Q.length>cap)return {cap:Q.length};
 }
 const R=Array.from({length:Q.length},()=>[]),d=E.map(out=>out.filter(j=>j>=0).length);
 E.forEach((out,i)=>out.forEach(j=>{if(j>=0)R[j].push(i)}));
 const queue=[];d.forEach((x,i)=>{if(!x)queue.push(i)});
 for(let i=0;i<queue.length;i++)for(const j of R[queue[i]])if(--d[j]===0)queue.push(j);
 let l=new Map,z=0,word="";
 while(d[z]===1&&!l.has(z)){l.set(z,word.length);const b=E[z].findIndex(j=>j>=0&&d[j]>0);word+=b;z=E[z][b];}
 const pre=l.get(z),period=pre==null?"":word.slice(pre);
 const leaks=pre==null?null:[...l].filter(([v,k])=>k>=pre&&E[v].some(j=>j>=0&&d[j]===0)).length;
 let s=new Array(Q.length).fill(0n);s[0]=1n;const h=[];
 for(let k=0;k<Math.max(45,Q.length+1);k++){
  h.push(String(s.reduce((a,b)=>a+b,0n)));const T=s.map(()=>0n);
  for(let i=0;i<s.length;i++)if(s[i])for(const j of E[i])if(j>=0)T[j]+=s[i];
  s=T;
 }
 return {pre,period,word,leaks,n:Q.length,live:d.filter(x=>x>0).length,branch:d.filter(x=>x>1).length,h,
 liveEdges:E.map((out,i)=>d[i]?out.map(j=>j>=0&&d[j]>0?1:0):null).filter(Boolean)};
}

const r=build(5),RR=r,m=build(5,true),F=m.hist[m.steady],P=r.hist[r.steady],B=P.filter(x=>!has(F,x));
let stats={total:B.length,branches:0,leaks:0,maxPre:0,maxCount:0,last:0,period:{},example:null};
for(const S of B){
 const A=seq(r,S),a=syncWord(5,A);if(a.cap)throw Error("too large");
 stats.branches+=+(a.branch>0);stats.leaks+=+(a.leaks>0);
 stats.maxPre=Math.max(stats.maxPre,a.pre??0);stats.maxCount=Math.max(stats.maxCount,...a.h.map(Number));
 const last=a.h.findLastIndex(h=>h!=="1");
 if(last>stats.last){stats.last=last;stats.example={A,...a};}
 stats.period[a.period]=(stats.period[a.period]||0)+1;
}
if(String([r.steady,m.steady,P.length,F.length])!=="19,28,1619,1775")throw Error("frontiers");
if(stats.total!==39||stats.branches||stats.leaks||stats.maxPre!==15||
   stats.maxCount!==2||stats.last!==14||stats.period["00000"]!==39)throw Error("fringe");
const a=[287,329,358,443,444], x=a.reduce((s,i)=>s|r.bits[i],0n);
if(!has(P,x)||has(F,x)||a.some(i=>!has(F,x^r.bits[i])))throw Error("quintuple");
const y=syncWord(5,a);
if(y.n!==14||y.word.slice(0,3)!=="101"||y.h.some(k=>k!=="1"))throw Error("unique word");
const z=[112,423,458].reduce((s,i)=>s|r.bits[i],0n);
if(!has(r.hist[18],z)||has(r.hist[19],z))throw Error("sharp width");
console.log(stats);
```

[Parallel result.] Euler independently obtained the five-step persistence and narrow fringe and used a single reverse-support automaton to [classify every family by its growth](https://github.com/eliottcassidy2000/math/commit/8c0fcee25947b6332ddfcb3c8f3db88c237de69f), including possibly nonmaximal families. The concrete five-way failure of synchronization and the sharp common-merge deadline here use the distinct, singleton-initialized frontier.
