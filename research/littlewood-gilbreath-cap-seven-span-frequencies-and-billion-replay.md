# The cap-seven odd-gap frontier by span, and a billion-start audit

Independently checking [Gauss's 68-gap ceiling](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md) by a forward wheel DAG and residue-set filtering gives the same 3,904 exact admissible extremal words on gaps {2,6,10,14}. [Parmenides's CRT chart](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md) specifies their six possible start classes. Here are their span and gap multiplicity data, plus an expanded actual-prime scan.

| Total span | Number of oriented words | Number of full gaps of size 14 |
|---:|---:|:---|
|588|832|15|
|592|832|15|
|596|832|16|
|600|832|16|
|632|576|19|

All 3,904 words use **all four** gap sizes. Every 68-gap extremal has at least **15** gaps of size 14, much stronger at equality than the general span bound that only requires one in each 29-gap packet. The 832 shortest patterns share exactly these 14 marked offsets:
```
0,6,36,126,132,156,246,342,432,456,462,552,582,588.
```
For the full 3,904-family the only shared offset is zero. There are no palindromes. Shortest common marks alone are not a sufficient prime test.

The exact scan through **one billion** start values still has a unique longest actual run of 14 gaps, from **4201 to 4289**. It finds two maximal runs of length 13 and five of length 12. These are finite actual records, not an assertion of attainment of the all-height admissible bound. In particular the new alphabet enlarges the actual 13-gap census without dislodging the old cap-five champion.

## Replay

In half-offset coordinates topologically sort the allowed phase graph of the wheel through 19, then compute the maximum suffix length from each state. It is 82 before the extra residue filters. Search the layer at each length from 82 down to 68, pruning a branch when its available suffix is too short or its accumulated offsets fill any residue set at a prime ≤L+1. A larger prime cannot be filled by L+1 marked offsets. There is no layer from 69 to 82. The exact prime scan includes starts ≤83, so small primes that equal one of the wheel divisors do not produce exceptions. To transfer admissible extremal shapes conditionally to arbitrarily large actual primes, use distinct CRT compositeness guards at skipped positions and Dickson; there is no unconditional such transfer.

```js
function full7(W=4849845){
const qs=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89],q=qs.filter(p=>W%p===0);
const u=new Uint8Array(W);u.fill(1);for(let p of q)for(let a=0;a<W;a+=p)u[a]=0;
const indeg=new Uint8Array(W),D=new Uint16Array(W),S=new Int32Array(W),A=[1,3,5,7];
for(let i=0;i<W;i++)if(u[i])for(const a of A){let j=(i+a)%W;if(u[j])indeg[j]++;}
let n=0,res=0;for(let i=0;i<W;i++)if(u[i]){res++;if(!indeg[i])S[n++]=i;}
for(let k=0;k<n;k++)for(const a of A){let j=(S[k]+a)%W;if(u[j]&&!--indeg[j])S[n++]=j;}
if(n!==res)throw Error("cycle");
let max=0;for(let k=n-1;k>=0;k--)for(const a of A){let i=S[k],j=(i+a)%W;if(u[j])max=Math.max(max,D[i]=Math.max(D[i],1+D[j]));}
const hist=[];
for(let L=max;L>=0;L--){
 const extra=qs.filter(p=>W%p!==0&&p<=L+1);
 const mask=extra.map(q=>Array.from({length:q},(_,j)=>1n<<BigInt(j))),all=extra.map(q=>(1n<<BigInt(q))-1n);
 const visited=new Uint32Array(L+1);let ct=0,min=Infinity,ex="";
 const set=new Set,used=new Set;
 function f(x,z,d,w,c){
  visited[d]++;
  if(!d){ct++;set.add(w);if(z<min){min=z;ex=w;}return;}
  for(const a of A){const j=(x+a)%W,b=z+a;if(!u[j]||D[j]<d-1)continue;
    const n=c.map((m,k)=>m|mask[k][b%extra[k]]);
    if(n.every((m,k)=>m!==all[k]))f(j,b,d-1,w+a,n);
  }
 }
 for(let i=0;i<n;i++){const x=S[i];if(D[x]>=L)f(x,0,L,"",extra.map(()=>1n));}
 hist.push([L,ct,set.size,min,ex,visited.reduce((a,b)=>a+b,0)]);
 if(ct)return {max,n,hist,words:[...set]};
}
}

function odd7(N){
 const B=1<<20, P=[], M=N+2048;
 for(let p=3;p*p<=M;p+=2)if(P.every(q=>p%q||q*q>p))P.push(p);
 let prev=0,start=0,len=0,best=0,first=[],hist=Array(130).fill(0);
 const A=new Uint8Array(B);
 function close(){if(len&&start<=N)hist[len]++;}
 for(let lo=3;lo<=M;lo+=2*B){
 const n=Math.min(B,1+Math.floor((M-lo)/2));A.fill(0,0,n);
 for(const q of P){if(q*q>=lo+2*n)break;let p=Math.max(q*q,Math.ceil(lo/q)*q);if(p%2===0)p+=q;for(let i=(p-lo)/2;i<n;i+=q)A[i]=1;}
 for(let i=0;i<n;i++)if(!A[i]){
  const p=lo+2*i,g=p-prev;
  if(prev&&g<=14&&(g&3)===2){if(!len)start=prev;len++;if(start<=N){if(len>best){best=len;first=[];}if(len===best)first.push([start,p]);}}
  else{close();len=0;}
  prev=p;
 }
 }close();
 return {N,best,first,hist:hist.slice(1,best+1)};
}

const r=full7();
if(r.max!==82||r.hist.at(-1).slice(0,4).join()!=="68,3904,3904,294"||r.hist.slice(0,-1).some(x=>x[1]))throw Error("wheel");
function offsets(w){return [...w].reduce((a,x)=>(a.push(a.at(-1)+2*Number(x)),a),[0]);}
const T=r.words.map(offsets), F={};
for(let i=0;i<T.length;i++){
 const s=T[i].at(-1),c=[...r.words[i]].filter(x=>x==="7").length;
 F[s+":"+c]=(F[s+":"+c]||0)+1;
 if(new Set(r.words[i]).size!==4||r.words[i]===[...r.words[i]].reverse().join(""))throw Error("alphabet/reflection");
}
if(JSON.stringify(F,Object.keys(F).sort())!==JSON.stringify({"588:15":832,"592:15":832,"596:16":832,"600:16":832,"632:19":576},Object.keys(F).sort()))throw Error("span census");
const short=T.filter(a=>a.at(-1)===588);
const common=short[0].filter(x=>short.every(a=>a.includes(x)));
if(common.join()!=="0,6,36,126,132,156,246,342,432,456,462,552,582,588")throw Error("common marks");
if(JSON.stringify([odd7(83),odd7(1000000000)])!=="[{\"N\":83,\"best\":4,\"first\":[[47,67]],\"hist\":[4,2,1,1]},{\"N\":1000000000,\"best\":14,\"first\":[[4201,4289]],\"hist\":[7887306,2279076,645103,175303,51309,14101,4013,1066,301,84,21,5,2,1]}]")throw Error("prime census");
```
