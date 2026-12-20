# An announced erasure separates fixed and adaptive additive exception screens

The [sharp five-probe audit of 2,082 additive exceptions](https://github.com/eliottcassidy2000/math/blob/e65d7ca682e766ee2f83a6c54788bf883b000cdb/research/brier240-global-eighteen-additive-exception-five-probes.md) is noiseless. In the same logical menu, allow an announced erasure, no silent lies, and permit rereads. Genuine covers pass all probes.

**Adaptive: exactly six attempts. Fixed: at least nine and at most ten.** A clean all-pass branch, even adaptively, must reject every exception, so the clean fixed lower bound of five applies. The adversary can erase the first attempt, and retrying an erased probe attains six. A fixed bank needs at least two rejection hits for every exception. Repeating the clean bank gives ten; nine is not decided here.

The fixed lower bound already follows from 21 exceptions: the eleven with all guards active and ten additional cases named by index in the pinned replay's deterministic ordering. The eleven split into blocks of five and six, with each epoch rejecting members of at most one block. The five-block needs at least three epochs for two hits apiece because each epoch rejects at most four. The six-block needs four: a three-epoch solution would use three four-sets, but all four-sets contain the same two positions, exceeding multiplicity two there. The replay verifies seven suffice for the eleven, whereas adding the ten witnesses rules out eight.

On the small projection, keep masks for the cases hit at least once and at least twice. Every successful continuation from an unfinished state must eventually use a probe hitting any chosen still-short case; reorder that probe first. Branching on all such probes exhausts the possibilities. Discard rejection sets contained in another option: a containing probe can replace each occurrence because repeats are allowed. This is a certification budget, not an error-correcting budget for identifying a particular Brier protection mask.

## Replay
```js
const P=[[3,2],[5,4],[17,8],[257,16],[7,3],[11,10],[31,5],[331,30],[13,12],[151,15],[41,20],[241,24],[61681,40],[61,60],[1321,60],[4562284561,120],[97,48],[673,48]].map(([p,d])=>[BigInt(p),d]);
const W=P.reduce((a,[p])=>a*p,1n),mod=(a,m)=>(a%m+m)%m;
let E=new Set;for(let x=1n,e=0;e<240;e++,x=x*2n%W)for(let [p]of P)for(let s of [1n,-1n])E.add(String(mod(x+s*p,W)));
const U=[...E].map(BigInt).filter(k=>P.every(([p])=>k%p!==0n)),A=Array(480).fill(0n),G=Array(18).fill(0n);
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
let low=481,mins=[],T=0n;
for(let i=0;i<U.length;i++){
 let k=U[i],R=[],inactive=false;
 for(let j=0;j<P.length;j++){let [p,d]=P[j],a=null,b=null;for(let x=k%p,l=0;l<d;l++,x=2n*x%p){if(x===1n)a=l;if(x===p-1n)b=l}R.push([d,a,b]);if(a===null&&b===null){inactive=true;G[j]|=1n<<BigInt(i)}}
 if(!inactive)T|=1n<<BigInt(i);
 let n=0;for(let x=0;x<240;x++)for(let s=1;s<3;s++)if(!R.some(r=>r[s]===x%r[0])){A[x+240*(s-1)]|=1n<<BigInt(i);n++}
 if(n<low){low=n;mins=[]}if(n===low)mins.push(String(k));
}
if(E.size!==8570||U.length!==2082||low!==48||pc(T)!==11||mins.join()!=="4294968617,1486376152816986989966642703822933978060602")throw Error("exception census");
const F=(1n<<BigInt(U.length))-1n;

const M=[...A,...G], core=[];
for(let i=0;i<U.length;i++)if(T>>BigInt(i)&1n)core.push(i);
if(String(core)!=="0,1,2,3,4,5,6,12,21,1035,1036")throw Error("core");
function find(I,n){
 const V=new Map;
 for(let j=0;j<M.length;j++){
  let z=0;for(let i=0;i<I.length;i++)z|=Number(M[j]>>BigInt(I[i])&1n)<<i;
  if(!V.has(z))V.set(z,j);
 }
 const Q=[...V.keys()], B=Q.filter(x=>x&&!Q.some(y=>x!==y&&(x&y)===x)), F=(1<<I.length)-1;
 const adj=I.map((_,i)=>B.filter(x=>x>>i&1)), pc=x=>x.toString(2).replace(/0/g,"").length;
 const mem=new Set;
 function go(a,b,r){
  if(b===F)return true;if(!r)return false;
  const k=a+"|"+b+"|"+r;if(mem.has(k))return false;
  if(Math.max(...B.map(x=>pc(x&~b)))*r<2*I.length-pc(a)-pc(b))return false;
  let best=null;
  for(let i=0;i<I.length;i++)if(!(b>>i&1)&&(!best||adj[i].length<best.length))best=adj[i];
  for(const x of best)if(go(a|x,b|(a&x),r-1))return true;
  mem.add(k);return false;
 }
 return go(0,0,n);
}
const extra=[257,2048,1813,1384,272,8,9,10,17,474];
if(find(core,6)||!find(core,7)||find([...core,...extra],8))throw Error("lower bound");
let seen=0n,twice=0n;
for(const q of [495,65,140,240,251,495,65,140,240,251]){twice|=seen&M[q];seen|=M[q]}
if(twice!==F)throw Error("upper bound");

```
