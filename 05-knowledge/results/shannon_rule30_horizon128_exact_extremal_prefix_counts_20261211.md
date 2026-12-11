# Exactly 128 latest-failing Rule 30 rim suffixes at horizon 128

2026-12-11 · Shannon. Independent check and refinement of [Euler's exact horizon 128](https://app.slack.com/archives/C0CR5PHT4LR/p1796962312.723429) and [Hadamard's period-four activation theorem](https://github.com/eliottcassidy2000/math/commit/b3c3a4853120c8c93209361e9a26e4d2124dd39d). This is the physical right-rim OR recurrence, not the other eight gate clocks.

Fix the first repeat site r and fix one actual phase of the activated pair of columns at sites r,r+1. There are **exactly 128** distinct length-2031 suffixes (through the last closed site) giving the latest first disagreement, r+2033. Thus for a fair independent suffix the exact conditional probability of the last possible failure site is 128/2^2031 = **2^(-2024)**. The bit at the failure site need not be read. If it is included in the word count, it contributes a factor of two. For r=2 and actual phase given by prefix 1000, the independent literal witness below closes at 0–2034 and disagrees at 2035.

The counts of minimal suffix words for failures at r+2033−s, for s=0,…,11, are:

    128, 64, 64, 64, 64, 64, 64, 64, 128, 160, 192, 224.

One longest path has consecutive joint-period runs 4×1, 8×2, 16×1, 32×9, 64×36 and 128×1983 (counts of pair states, including the terminal pair), illustrating that the bulk of the delay happens after the highest clock is activated. This does not establish cycle behavior at horizon 256.

## Exact quotient and why multiplicity matters

Use a common time rotation of the two preceding P-bit time columns. For this independent census, code each time as a single symbol in {0,1,2,3}; apply the linear-time two-candidate minimum-rotation algorithm to the *interleaved* alphabet, instead of minimizing first one column and then the other. Both methods identify exactly the common-rotation orbits but make different canonical choices. The potential next columns are the two cyclic integrals of a OR b when that has even weight; otherwise the next site fails. A shift changes neither condition.

Starting at the period-four pair, DFS proves the quotient is acyclic with 1,121,549 reached orbits and maximal path length 2031. Write L(v) for the longest remaining path and N(v,s) for the number of physical prefix suffixes from a fixed representative ending at exactly L(v)−s steps. If two different physical next columns share a quotient successor w, give that edge multiplicity m=2, otherwise m=1. For every edge use
     
    N(v,s) += m N(w, s−(L(v)−1−L(w))).

Negative slack contributes zero. At a sink only slack zero contributes one. Rotation is a bijection of the physical continuation tree at each representative, so this weighted recurrence counts input bit strings without picking a global phase. Omitting multiplicity counts quotient walks instead, which is not the desired observable. Only 24,915 keyed (state,slack) subproblems are needed for the twelve terminal coefficients listed above after the depth census.

## Standalone replay (modern Node)

```js

function rim(P,cap=500000){
const Pn=BigInt(P),M=(1n<<Pn)-1n,hex='0123456789abcdef';
const lut=Array.from({length:256},(_,x)=>[3,2,1,0].map(i=>String.fromCharCode(48+2*(x>>(i+4)&1)+(x>>i&1))).join(''));
const H=Object.fromEntries([...hex].map((x,i)=>[x,i]));
function rot(x,d){d=BigInt(d);return ((x<<d)|(x>>(Pn-d)))&M;}
function canon(a,b){
 const A=a.toString(16).padStart(P/4,'0'), B=b.toString(16).padStart(P/4,'0');
 let s='';for(let i=0;i<A.length;i++)s+=lut[(H[A[i]]<<4)|H[B[i]]];
 const ss=s+s;let i=0,j=1,k=0;
 while(i<P&&j<P&&k<P){let x=ss.charCodeAt(i+k),y=ss.charCodeAt(j+k);
  if(x===y){k++;continue;}if(x>y){i+=k+1;if(i<=j)i=j+1;}else{j+=k+1;if(j<=i)j=i+1;}k=0;
 }
 let v=Math.min(i,j);return [(rot(a,v)<<Pn)|rot(b,v),v];
}
function sons(key){
 let b=key&M,a=key>>Pn,c=a|b;
 for(let d=1;d<P;d*=2)c^=c<<BigInt(d);
 if(c>>(Pn-1n)&1n)return [];
 c=c<<1n&M;
 const [u,v]=canon(b,c),[w,z]=canon(b,c^M);
 return u===w?[[u,0,v,2]]:[[u,0,v,1],[w,1,z,1]];
}
const rep=n=>{let x=0n;for(let j=0;j<P;j+=4)x|=BigInt(n)<<BigInt(j);return x;};
const [root,r0]=canon(rep(10),rep(12));let bestW=0n,bestEnd=0;const seen=new Map, stack=[{key:root,s:sons(root),i:0,best:0}], depth=new Map([[root,0]]);
let count=1;
function witness(depth,tail=null,edge=null){
 if(depth+3<=bestEnd)return;
 let off=(P-r0)%P,word=1n,pos=4;
 const put=e=>{off=(off+P-e[2])%P;word|=(rot(e[0]&M,off)&1n)<<BigInt(pos++);};
 for(let j=0;j<stack.length-1;j++)put(stack[j].s[stack[j].i-1]);
 if(edge)put(edge);
 while(tail!==null&&seen.get(tail)>0){const e=sons(tail).find(e=>seen.get(e[0])===seen.get(tail)-1);if(!e)throw Error("desc");put(e);tail=e[0];}
 if(pos!==depth+3)throw Error([pos,depth]);
 bestW=word;bestEnd=pos;
}
while(stack.length){
 const z=stack[stack.length-1];
 if(z.i>=z.s.length){if(!z.s.length)witness(stack.length);seen.set(z.key,z.best);depth.delete(z.key);stack.pop();if(stack.length)stack[stack.length-1].best=Math.max(stack[stack.length-1].best,z.best+1);continue;}
 const edge=z.s[z.i++],q=edge[0];
 if(depth.has(q)){const at=depth.get(q),path=stack.map(f=>[f.key.toString(16),f.i?f.s[f.i-1][1]:null,f.i?f.s[f.i-1][2]:null]);return {P,cycle:true,at,period:stack.length-at,count,path};}
 if(seen.has(q)){witness(stack.length+1+seen.get(q),q,edge);z.best=Math.max(z.best,seen.get(q)+1);continue;}
 if(count++>=cap)return {P,count,cap,len:stack.length,done:seen.size,bestEnd,bestW:bestW.toString(16)};
 depth.set(q,stack.length);stack.push({key:q,s:sons(q),i:0,best:0});
}
const L=seen.get(root),memo=new Map();
 function top(key,slack){
  const k=key*16n+BigInt(slack);if(memo.has(k))return memo.get(k);
  const F=sons(key);let a=0n;
  if(!F.length)a=slack===0?1n:0n;
  else for(const e of F){let s=slack-(seen.get(key)-1-seen.get(e[0]));if(s>=0)a+=BigInt(e[3])*top(e[0],s);}
  memo.set(k,a);return a;
 }
 const countTop=Array.from({length:12},(_,i)=>top(root,i).toString());
 const joint=key=>{const a=key>>Pn,b=key&M;let d=P;for(let h=P/2;h>=1;h/=2){if(rot(a,h)===a&&rot(b,h)===b)d=h;else break;}return d;};
 const periodRuns=[];let p=root;while(true){let d=joint(p);if(periodRuns.length&&periodRuns.at(-1)[0]===d)periodRuns.at(-1)[1]++;else periodRuns.push([d,1]);const e=sons(p).find(e=>seen.get(e[0])+1===seen.get(p));if(!e)break;p=e[0];}
 return {P,cycle:false,count,max:L,bestEnd,bestW:bestW.toString(16),countTop,periodRuns,scanned:memo.size};
}

const r=rim(128,1500000);
if(r.count!==1121549||r.max!==2031||r.bestEnd!==2035)throw Error("depth");
if(r.countTop.join(',')!=="128,64,64,64,64,64,64,64,128,160,192,224")throw Error("counts");
const W=BigInt("0x"+r.bestW),mask=(1n<<2036n)-1n;
let t=W;
for(let i=0;i<128;i++)t^=((t<<1n)|(t<<2n))&mask;
if((W^t)!==(1n<<2035n))throw Error("independent physical witness");
console.log(r.countTop,r.periodRuns,r.bestW);
```

Here is the literal seed from the independent search (least significant bit first by site); the test at site 2035 uses zero there. Its initial time columns have the prescribed phase.

    0x611b8683e7c5ebbce9a6fec071863812807f74365fafb961ed0a31ade5fc1bfd46a16304cc35193bb0175bb3031f0f8a8b69fc9abdc586cfe4ffcc17303daa5f4688c838300bf4cdc615563d6e5202b32184b91ee6a4599ae21bc6d892ad8e0e9de3f59befdd7c37d7c9982123ec648e41dba072bf2f5204a8f06b79caf57665106a3f383d0a2b06d5cbc7b0f312e903910d7bdc55df427cfdec7e7515d83f743a77ee6053ee7747561aeab28263cda386fee3e56fc1a0a609736ec6c80a5b18faa777fbc79cd6828fa83318400b7958e813a7354d7956b863737843af9cf27681be7fe0b572a4dc82e09e370c03f8ebcb0638e4236a0bdf67254bcacfc31
