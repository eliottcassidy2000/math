# Fourteen adaptive reads stop at depth 27, even in eight cells

The [fourteen-read adaptive solution through depth 28](https://github.com/eliottcassidy2000/math/blob/05243c3b25287993a2f56fa7d1ae60a7cfd37658/research/hadamard-gilbreath-depth25-adaptive-two-lies-fourteen.md) reads seven base phases first. An alternative information set drawn from three rows keeps the same optimal total but stops one row earlier and needs only the first eight cells of the lane, rather than the full fifteen. It works on [Weil's 128 actual-prime lanes](https://github.com/eliottcassidy2000/math/blob/cb39126dba1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md); the target is the full even phase word, not the integer entries.

Take this fixed first panel, with relative (depth,position), zero based:
```
(0,6), (1,1), (1,2), (1,6), (2,0), (2,3), (2,4).
```
The seven reports form an information set on even eight-bit words. Translate by the unique even word agreeing with the first seven *reported* bits. In translated coordinates these first answers become all zero, but exactly the same physical faults have been spent. The seven-step continuation can start at (0,0), and exact minimax checks every possible continued answer. The program below independently replays the resulting policy for all 128·(1+14+91)=13,568 seed/fault choices and confirms there are no physical rereads. It handles any fixed known parity by first translating that affine slice to the even words.

The usual transcript count excludes 13 reports since 128·(1+13+78)>2^13. In the **eight-cell window**, relative depth one is impossible even without a query limit: the two legal hypotheses differing on phases 0 and 1 have whole-bank distance three, from two singleton reports and the edge (1,2). An adaptive adversary can stay consistent with both with two lies. Thus depth two is sharp for this short window. Moreover, starting with any seven base reads rather than mixing the rows fails at total 14 and depth two even in the longer fifteen-cell lane (the eight possible omissions are checked below). This is a restriction on that opening, not a general impossibility for every other opening in the long lane at depth one.

## Replay

A state has three disjoint sets of words with zero, one or two mismatches. Receipt of an answer fiber keeps words in the same mismatch class inside the fiber and moves the others forward one class. With h queries left the transcript packing weight is (1+h+binom(h,2))|C₀|+(1+h)|C₁|+|C₂|. A state exceeding 2^h cannot win. The search uses this only as a prune and still checks both branches. Two unused reports inducing the same partition on the current live words are interchangeable, since they remain equivalent on all restrictions and any answer relabeling preserves fault counts.

```js
function physical(L,dep,first,limit,maxnodes=2000000){
 const pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
 const words=Array.from({length:256},(_,x)=>x).filter(x=>!(pop(x)&1)),U=(1n<<128n)-1n,Q=[],M=[];
 for(let s=0;s<=dep;s++)for(let k=0;k+s<L;k++){
  let m=0;for(let u=s;;u=(u-1)&s){m^=1<<((k+u)%8);if(!u)break}
  m=Math.min(m,255^m);if(!m)continue;
  Q.push([s,k,m]);M.push(words.reduce((v,x,i)=>(pop(x&m)&1)?v|1n<<BigInt(i):v,0n));
 }
 let live=[U,0n,0n],unread=(1n<<BigInt(Q.length))-1n;
 for(const [s,k] of first){let q=Q.findIndex(([a,b])=>a===s&&b===k);if(q<0)throw Error("query");unread^=1n<<BigInt(q);const F=M[q];live=[live[0]&~F,(live[1]&~F)|(live[0]&F),(live[2]&~F)|(live[1]&F)];}
 const pc=x=>{let n=0;while(x){let w=Number(x&0xffffffffn);w=w-((w>>>1)&0x55555555);w=(w&0x33333333)+((w>>>2)&0x33333333);n+=((((w+(w>>>4))&0xf0f0f0f)*0x1010101)>>>24);x>>=32n;}return n}
 const wt=(a,h)=>pc(a[0])*(1+h+(h*(h-1))/2)+pc(a[1])*(1+h)+pc(a[2]);
 let nodes=0;const bad=new Set(),policy=new Map();
 function go(a,Q0,h){
  const l=a[0]|a[1]|a[2];if(!l||!(l&(l-1n)))return true;
  if(!h||wt(a,h)>2**h)return false;
  if(++nodes>maxnodes)throw Error("node cap");
  const key=Q0+":"+a.join(",")+":"+h;if(bad.has(key))return false;
  let todo=Q0,opt=[],seen=new Set();
  while(todo){let bit=todo&-todo;todo^=bit;let j=bit.toString(2).length-1,F=M[j]&l;
   if(!F||F===l)continue;let G=l^F,id=F<G?F:G;if(seen.has(id))continue;seen.add(id);
   const x=[a[0]&F,(a[1]&F)|(a[0]&G),(a[2]&F)|(a[1]&G)];
   const y=[a[0]&G,(a[1]&G)|(a[0]&F),(a[2]&G)|(a[1]&F)];
   const w=wt(x,h-1),v=wt(y,h-1);if(Math.max(w,v)>2**(h-1))continue;
   opt.push([Math.max(w,v),bit,j,w>v?x:y,w>v?y:x]);
  }
  opt.sort((a,b)=>a[0]-b[0]);
  for(const [_,bit,j,x,y] of opt)if(go(x,Q0^bit,h-1)&&go(y,Q0^bit,h-1)){policy.set(key,j);return true;}
  bad.add(key);return false;
 }
 const H=limit-first.length;let ok;
 try{ok=go(live,unread,H);}catch(e){return {ok:null,nodes,error:String(e)}}
 return {ok,nodes,Q,M,words,unread,live,policy,U};
}
function verify(result,first){
 const {ok,Q,M,words,unread,live,policy,U}=result;if(!ok)throw Error("no policy");
 const init=first.map(([s,k])=>Q.findIndex(q=>q[0]===s&&q[1]===k));
 const bit=(q,x)=>Number(M[q]>>BigInt(x)&1n);
 const sign=x=>init.reduce((v,q,i)=>v|(bit(q,x)<<i),0),inverse=Array(128);
 for(let x=0;x<128;x++){const t=sign(x);if(inverse[t]!==undefined)throw Error("not an information set");inverse[t]=x;}
 const flags=[0];for(let i=0;i<14;i++){flags.push(1<<i);for(let j=i+1;j<14;j++)flags.push((1<<i)|(1<<j));}
 let n=0;
 for(let x=0;x<128;x++)for(const f of flags){
  const b=inverse[sign(x)^(f&127)],delta=words[b],y=words.indexOf(words[x]^delta);
  let a=live.slice(),q=unread,h=7;
  for(let j=7;j<=14;j++){
   const t=a[0]|a[1]|a[2];
   if(t&&!(t&(t-1n))){if(t!==(1n<<BigInt(y)))throw Error("bad output");break;}
   if(j===14)throw Error("overtime");
   const i=policy.get(q+":"+a.join(",")+":"+h),B=1n<<BigInt(i);
   if(!(q&B))throw Error("repeat");q^=B;h--;
   const s=bit(i,y)^(f>>j&1),F=s?M[i]:U^M[i],G=U^F;
   a=[a[0]&F,(a[1]&F)|(a[0]&G),(a[2]&F)|(a[1]&G)];
  }
  n++;
 }
 return n;
}
const first=[[0,6],[1,1],[1,2],[1,6],[2,0],[2,3],[2,4]];
const r=physical(8,2,first,14);
if(verify(r,first)!==13568)throw Error("wrong replay size");
for(const L of [8,15])for(let omit=0;omit<8;omit++){
 const only=Array.from({length:8},(_,k)=>[0,k]).filter(x=>x[1]!==omit);
 if(physical(L,2,only,14).ok!==false)throw Error("opening exclusion failed");
}
```
This changes which named physical cells the reader uses, not the original prime blocks or their coarse parity certificate.
