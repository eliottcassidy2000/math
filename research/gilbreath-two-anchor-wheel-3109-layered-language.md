# Two anchors at wheel cutoff 3109 via exact suffix languages

This removes the extra internal prime used in [the one-anchor repair](https://github.com/eliottcassidy2000/math/blob/fdbcaef0b66278dd24692a17f4896f4501719c52/research/gilbreath-wheel-3109-one-anchor-seam-repair-and-binary-reference-height-defect.md), and extends [the projected seam solver](https://github.com/eliottcassidy2000/math/blob/e49a1084f41e5e998ee520c3395eb2efc74886a6/research/gilbreath-wheel-dynamic-state-coalescence-3203.md). Two endpoint primes (3 and 16,290,089), the full indexed mod-4 ending word and the wheel through 3109 suffice. No internal rank anchor, cap or height reads are used. This is a finite result only.

## Transfer and quotient

Represent all admissible half-gap words as the paths of a layered labeled graph. In layer i the arithmetic state is the candidate prime position, with transitions x<y between the allowed earliest/latest index bounds and the prescribed mod-4 classes. Every label (y-x)/2 is a half-gap. At a forced cut there is a single prime position, established by the two-endpoint envelope, not supplied separately.

To fold the language once, initialize the state set with all pairs (a,q) of first label a and state q reached. On output z the new state set is all pairs (b,r) for which some (a,q) in the previous state can take an input edge q--b-->r with |a-b|=z. This determinization is exact: the retained pair keeps the only previous input letter still needed, plus the old continuation. Bottom-up merge states in each layer with identical labeled maps to next-layer classes; their suffix languages are identical by induction. Thus we compress continuations, not prefixes or isolated heights.

## Finite replay

Use blocks of 512 output sites plus a right collar of 180, expanding endpoints out to forced ranks when needed. Use the same exact fold on each window's full word language. A singleton language at any time remains singleton; the test therefore covers the whole window's valid output at row 180. The overlap ensures these windows cover every affected output site at row 180. To their left, all input ranks are forced far enough that the row-180 dependency cones cannot reach the first ambiguity (rank 647,794); those output cells need no language replay. There are no valid output columns after N-181 (zero-based). No independence across overlapping windows is needed.

All 783 windows collapse by row **164**; max minimized layer width **1,691** and max total minimized vertices **28,800** in one window. In particular the window [1,027,731,1,028,154] enclosing the previous 2,225,025-product barrier collapses by row **64** with peak layer width **119**. The checks allow any increasing wheel sequence with the named endings, not merely consecutive primes. The earliest reference has binary row146 (independently checked on the unanchored earliest tape); the leading ones through164 are checked directly from the common initial 164 half-gaps with the initial prime-2 gap prepended. Row164 is common throughout (the 180-collar also covers row164, except the last 16 output positions: the last window extends to N and has singleton there by 164). The binary recursion certifies the finite wall.

## Runnable JS

```js
const replay = (cut,N=1048576,H=256,limit=200000)=>{
const M=16290089, s=new Uint16Array(M+1); for(let p=2;p*p<=M;p++)if(!s[p])for(let j=p*p;j<=M;j+=p)if(!s[j])s[j]=p;
let P=[];for(let j=3;j<=M;j+=2)if(!s[j])P.push(j);
let C=[];for(let j=3;j<=P[N];j+=2)if(!s[j]||s[j]>cut)C.push(j);
let E=[0],L=Array(N+1);L[N]=C.length-1;for(let i=1;i<=N;i++){let j=E[i-1]+1;while((C[j]^P[i])&2)j++;E.push(j)}for(let i=N-1;i>=0;i--){let j=L[i+1]-1;while((C[j]^P[i])&2)j--;L[i]=j}
let ref=Int16Array.from(E.slice(1),(x,i)=>(C[x]-C[E[i]])/2);

let maxWidth=0,maxRow=0,worst=null,done=0,failed=[],evals=0,maxNodes=0;
function run(start,end,cap){
let chain=[[[ ]]], ids=new Map([[E[start],0]]);
for(let k=start;k<end;k++){
 let next=[], to=new Map();const lev=chain.at(-1);
 for(const [j,id] of ids)for(let y=Math.max(j+1,E[k+1]);y<=L[k+1];y++)if(!((C[y]^P[k+1])&2)){
   if(!to.has(y)){to.set(y,next.length);next.push([]);}
   lev[id].push([(C[y]-C[j])/2,to.get(y)]);
 }
 ids=to;chain.push(next);
}
function minimize(L){
 let ids=L.at(-1).map(()=>0),out=[ [[]] ];
 for(let i=L.length-2;i>=0;i--){let at=new Map(),nodes=[];ids=L[i].map(row=>{const es=row.map(([v,j])=>[v,ids[j]]).sort((a,b)=>a[0]-b[0]);const key=JSON.stringify(es);if(!at.has(key)){at.set(key,nodes.length);nodes.push(es)}return at.get(key)});out.push(nodes)}
 return out.reverse()
}
chain=minimize(chain);
function fold(L,lim){
 let ids=new Map(),G=[[[]]];
 for(const [v,j] of L[0][0])ids.set(v+','+j,[v,j]);
 let states=[[...ids.values()]];
 for(let k=1;k<L.length-1;k++){
 const lev=G.at(-1),next=[],to=new Map();
 for(let q=0;q<states.length;q++){
  const seen=new Map();
  for(const [a,j] of states[q])for(const [b,i] of L[k][j]){
   const z=Math.abs(a-b);if(!seen.has(z))seen.set(z,new Map());seen.get(z).set(b+','+i,[b,i]);
  }
  for(const [z,w] of seen){
   const key=[...w.keys()].sort().join(';');if(!to.has(key)){to.set(key,next.length);next.push([...w.values()]);}
   lev[q].push([z,to.get(key)]);
  }
 }
 if(next.length>lim)return null;
 states=next;G.push(next.map(()=>[]));
 }
 return minimize(G)
}

let width=0,nodes=0;
for(let t=0;t<=cap;t++){
 width=Math.max(width,...chain.map(a=>a.length));nodes=Math.max(nodes,chain.reduce((s,c)=>s+c.length,0));
 if(chain.every(v=>v.length===1&&v[0].length<=1))return {t,width,nodes};
 if(t<cap){chain=fold(chain,2000);if(!chain)return {t:-1,width,nodes};}
}
return {t:-1,width,nodes};
}
const target=180;
for(let i=647500;i<N-target;i+=512){let start=i,end=Math.min(N,i+512+target);while(E[start]!==L[start])start--;while(E[end]!==L[end])end++;const out=run(start,end,target);evals++;if(out.t<0){failed.push([start,end,out]);if(failed.length>=8)break;}else done++;if(out.width>maxWidth){maxWidth=out.width;worst=[start,end,out]};maxNodes=Math.max(maxNodes,out.nodes);maxRow=Math.max(maxRow,out.t);}
return {cut,done,evals,maxWidth,maxRow,maxNodes,worst,failed};
}
console.log(replay(3109));
```
