# A promised optimal Hoffman–Singleton bank: six adaptive reads versus seven fixed with one lie

Start from [Riemann's rooted matching bijection](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/research/hoffman-singleton-optimal-bank-rooted-matching-bijection.md) and [Fermat's inverse generator](https://github.com/eliottcassidy2000/math/blob/aef901eaef008939fedd5eb68f40d1cbc32f3429/research/hoffman-singleton-optimal-banks-root-pair-matching-address.md). The host is Hoffman–Singleton. Here a hidden, **already chosen optimal bank** comes from a known hub and known pair of omitted neighboring centers. The task is to identify which sixth matching edge was left out, by asking whether physical sites survive. This is not the 24-read task of finding a safe bank from unknown colors.

## Exact physical read alphabet

In each of the 1,050 known charts there are six candidates. For each of the six singleton tests there are two sites whose *absence* implements that test. For each of the 15 pair tests there are two sites whose *presence* implements it. The remaining sites give constant replies (six always present and two always absent). Thus every nonconstant ordinary read, after optional complementation, has weight at most two, and every singleton or pair is available twice at physically distinct sites. This is stronger than a pentagon name identifying the address: physical reads expose only designated subsets of the address fiber.

## Sharp budgets

For fixed reads, the six answer words need Hamming distance 1, 2 or 3 to handle no fault, one known erasure, or one adversarial wrong bit respectively. The exact minimum numbers are **4, 5, 7**. The replay checks the cut-bank feasibility exhaustively: whenever a query is added it can separate at most eight of the 15 pairs, so a branch is discarded only if its total number of still-required separations exceeds eight times its remaining reads. Constant queries never help. Each nonconstant test is available twice. For instance an optimal one-lie fixed bank uses normalized masks 1,6,10,18,36,40,48 in the labeling 1,2,4,8,16,32.

With one lie and feedback the exact minimum is **six** distinct physical reads. For a strategy of depth d, pad terminal branches to length d with ignored answers. For each of the six possible addresses there are d+1 distinct transcripts with zero or one lie, and transcripts from different addresses must be disjoint. Five reads would require 6·6>2^5. For sufficiency the replay searches depth six with the pair of candidate sets (no lie spent, one spent), never using a query type more than twice. The tree is verified by trying each true hidden address with a lie at every possible step or no lie. Inverting a physical answer to normalize a singleton does not change which replies are corrupt.

```js
const N=50,A=Array.from({length:N},()=>new Set),add=(u,v)=>{A[u].add(v);A[v].add(u)};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){
 add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);
 for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);
}
const pc=Array.from({length:64},(_,x)=>x.toString(2).replace(/0/g,'').length);
const Q=[], P=[];
for(let i=0;i<6;i++)for(let j=i;j<6;j++){
 Q.push((1<<i)|(1<<j));if(i<j)P.push([i,j]);
}
const only=(x,Y)=>{
 const a=[...A[x]].filter(y=>Y.includes(y));if(a.length!==1)throw Error('not a matching');return a[0];
};
let charts=0;
for(let u=0;u<N;u++){
 const h=[...A[u]],L=h.map(v=>[...A[v]].filter(x=>x!==u));
 for(let a=0;a<7;a++)for(let b=a+1;b<7;b++){
  const masks=Array(N).fill(0),counts=Array(64).fill(0);
  for(let k=0;k<6;k++){
   const eA=L[a][k],eB=only(eA,L[b]);masks[u]|=1<<k;
   for(let j=0;j<7;j++)if(j!==a&&j!==b){
    const x=only(eB,L[j]),y=only(eA,L[j]),p=only(x,L[a]),q=only(y,L[b]);
    for(const v of [h[j],x,y,p,q])masks[v]|=1<<k;
   }
  }
  for(const s of masks)counts[s]++;
  if(counts.some((x,i)=>x!==(i===63?6:i===0||pc[i]===2||pc[i]===5?2:0)))
   throw Error('wrong read alphabet');
  charts++;
 }
}
const separates=Q.map(q=>P.flatMap(([i,j],k)=>((q>>i^q>>j)&1)?[k]:[]));
function fixed(distance,len){
 const h=Array(15).fill(0);
 function go(i,r,need){
  if(need>8*r)return false;
  if(!r)return !need;
  if(i===Q.length)return false;
  for(let k=Math.min(2,r);k>=0;k--){
   let credit=0;
   for(const j of separates[i]){credit+=Math.min(k,Math.max(0,distance-h[j]));h[j]+=k;}
   if(go(i+1,r-k,need-credit))return true;
   for(const j of separates[i])h[j]-=k;
  }
  return false;
 }
 return go(0,len,15*distance);
}
for(const [d,n] of [[1,4],[2,5],[3,7]])
 if(fixed(d,n-1)||!fixed(d,n))throw [d,n];

const use=new Uint8Array(Q.length);
function tree(a,b,d){
 if(pc[a|b]<=1)return [a|b];
 if(!d || (d+1)*pc[a]+pc[b]>(1<<d))return null;
 for(let i=0;i<Q.length;i++){
  if(use[i]===2)continue;
  const q=Q[i],ra=a&q,rb=(b&q)|(a&~q),na=a&~q,nb=(b&~q)|(a&q);
  const weight=(c,e)=>d*pc[c]+pc[e];
  if(Math.max(weight(ra,rb),weight(na,nb))>(1<<(d-1)))continue;
  use[i]++;
  const yes=tree(ra,rb,d-1),no=yes?tree(na,nb,d-1):null;
  use[i]--;
  if(yes&&no)return [q,yes,no];
 }
 return null;
}
const T=tree(63,0,6);
if(!T)throw Error('no strategy');
for(let address=1;address<64;address*=2)for(let lie=0;lie<=6;lie++){
 let node=T,depth=0;const seen=new Map;
 while(node.length>1){
  const q=node[0];seen.set(q,(seen.get(q)||0)+1);
  const reply=Boolean(address&q)!==(depth===lie);
  node=node[reply?1:2];depth++;
 }
 if(node[0]!==address||depth>6||[...seen.values()].some(v=>v>2))throw [address,lie];
}
if(charts!==1050)throw charts;
```

This is a local noisy address code on the finite Hoffman–Singleton host. It makes no statement about how the hub and omitted centers could be found under a different promise, and does not transfer the atlas to the hypothetical degree-57 graph.
