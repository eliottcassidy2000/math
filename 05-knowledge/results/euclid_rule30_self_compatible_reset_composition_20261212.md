# A 28-bit Rule 30 reset that composes with itself in time

The [alternating reset](https://github.com/eliottcassidy2000/math/commit/3f81410039a4d9ebc5181bfe872069f3178c3402) has length \(5h-1\) at spatial inverse depth \(h\). That length is **not** always best. Exact prefix-image/suffix-fiber searches give shortest lengths
\[
 4,\ 9,\ 14,\ 19,\ 23,\ 27\qquad(h=1,\ldots,6).
\]
In addition, one length-28 reset at depth six matches its own outgoing boundary to its own prefix. Such a matching lets trims compose in time without a fresh alternating strip. In particular, depth \(6q\) has a reset of length \(28q\), and for general \(h\) the length is at most \(\tfrac{14}{3}h+O(1)\).

## Exact finite search

In read order (right to left) short witnesses at depths five and six are
\[
 01010101100110100000000,\qquad
 110101010000000100000000000 .
\]
To rule out a shorter word, split at a fixed midpoint. For each prefix, collect the image \(A\) of all incoming \(2h\)-bit states. For each suffix, compute the inverse fibers of its deterministic state map. The whole word resets exactly when the prefix image is contained in one suffix fiber. It suffices to check the fiber of one representative of \(A\); a rank larger than the largest fiber is an automatic failure. Searching exactly length one below a witness is enough since a reset remains a reset after any extra read. At depths four, five, six, lengths 18, 22 and 26 fail; the last audit examined 8,192 distinct prefix images against all 8,192 suffix maps with the rank pruning shown below. At depths four and five the optimum words respectively are all 128 extensions of the read prefix 010101010101 by seven bits and all 256 extensions of 010101011001101 by eight bits. Depth-six optimum is not counted here.

## The boundary interface composes

A depth-\(k\) reset \(G\) is *self-compatible* when the forced outgoing \(2k\)-bit register, written right to left, equals the first \(2k\) symbols of \(G\). The following depth-six word is self-compatible, forcing both the specified prefix and boundary \(P=101000101000\):
\[
 G=1010001010000000101001100000 .
\]
The witness is verified by all \(2^{12}\) incoming registers.

Given a depth-\(h\) reset \(W\) starting with \(P\), construct a depth-\((h+k)\) reset starting with \(G\). First read \(G\) at depth \(k\), which forces the first \(2k\) positions of the intermediate target (the required prefix \(P\)). Extend the physical target one symbol at a time so that the subsequent new intermediate writes spell the rest of \(W\) and then any \(2k\) padding bits. Each is possible uniquely because a prescribed new bit determines the required target bit in the left-permutive recurrence. The resulting length is \(|G|+|W|-2k+2k=|G|+|W|\).

On the intermediate target, after reading \(W\) the depth-\(h\) state is forced. Reading the padding then forces \(2k\) additional successive source bits. Their union with the known register after \(W\) is precisely the \(2(h+k)\)-bit outgoing register for the composite scan: each extra read adds one bit on the left, while the rightmost bit needed for the composite register is the rightmost one already in the register directly after \(W\). Thus the new word really resets and again starts with \(P\). Starting with \(G\) proves the bound on multiples of six. For residue \(r\in\{1,\ldots,5\}\), use the seed \(P\) followed by the alternating depth-\(r\) reset, then lift repeatedly. This gives \(28q+12+5r-1\) at depth \(6q+r\). The earlier sparse-noise argument accepts any universal reset, so its error can now use \(L2^L\) with this improved \(L\). These are fair-spatial-inverse results and do not concern deterministic seed columns.

## Replay

The executable tests the exact finite exclusions, independent witnesses and interface at depths seven and eight. It first derives every local transition from the literal Rule 30 update rule. The suffix-fiber containment audit is the only potentially long part.

```js

const range=n=>Array.from({length:n},(_,i)=>i);
function transition(h){
 const M=1<<(2*h),core=s=>{
  let w=2*h+1;
  for(let z=0;z<h;z++){
   let t=0;for(let i=0;i<w-2;i++)t|=((((s>>i)&1)^(((s>>(i+1))|(s>>(i+2)))&1))<<i);
   w-=2;s=t;
  }
  return s;
 };
 return [0,1].map(y=>range(M).map(s=>((s<<1)&(M-1))|(y^core(s<<1))));
}
function reset(h,cap=100000){
 const g=transition(h),M=g[0].length,S=(1n<<BigInt(M))-1n;
 const b=range(M).map(i=>1n<<BigInt(i)),images=g.map(a=>a.map(i=>b[i]));
 let Q=[S],W=[""],seen=new Set(Q);
 for(let at=0;at<Q.length&&Q.length<=cap;at++)for(let t=0;t<2;t++){
  let dst=0n;
  for(let i=0;i<M;i++)if(Q[at]&b[i])dst|=images[t][i];
  const word=W[at]+t;
  if((dst&(dst-1n))===0n)return {word,visited:Q.length};
  if(!seen.has(dst)){seen.add(dst);Q.push(dst);W.push(word);}
 }
 return {visited:Q.length};
}
function chain(h){
 const g=transition(h),M=g[0].length;
 const key=(a,b)=>a<b?a*M+b:b*M+a, Q=[],ix=new Map();
 function add(k){if(!ix.has(k)){ix.set(k,Q.length);Q.push(k);}return ix.get(k);}
 const roots=range(M).map(s=>add(key(g[0][s],g[1][s])));
 const T=[];
 for(let i=0;i<Q.length;i++){
  const a=Math.floor(Q[i]/M),b=Q[i]%M;
  T[i]=g.map(f=>{
   const u=f[a],v=f[b];
   return [u===v?-1:add(key(u,v)),(u^v)&1];
  });
 }
 return {roots,T};
}

function meet(h,L){
 const g=transition(h),N=g[0].length,a=L>>1,b=L-a;
 const flag=range(N).map(i=>1n<<BigInt(i));
 let pre=new Map();
 for(let w=0;w<1<<a;w++){
  let S=range(N);
  for(let t=a-1;t>=0;t--)S=[...new Set(S.map(s=>g[(w>>t)&1][s]))];
  const mask=S.reduce((z,i)=>z|flag[i],0n),i=S[0];if(!pre.has(mask))pre.set(mask,[i,w,S.length]);
 }
 const A=[...pre].sort((x,y)=>x[1][2]-y[1][2]);
 const mark=new Int32Array(N);let tested=0,processed=0;
 for(let w=0;w<1<<b;w++){
  const f=new Uint16Array(range(N));
  for(let t=b-1;t>=0;t--){const v=g[(w>>t)&1];for(let i=0;i<N;i++)f[i]=v[f[i]];}
  const buckets=Array(N).fill(0n),freq=new Uint16Array(N);let max=0;
  for(let i=0;i<N;i++){buckets[f[i]]|=flag[i];if(++freq[f[i]]>max)max=freq[f[i]];}
  for(const [z,[i,p,r]] of A){
   if(r>max)break;
   if(r>freq[f[i]])continue;
   tested++;
   if((z&buckets[f[i]])===z)return {h,L,pre:A.length,tested,word:p.toString(2).padStart(a,"0")+w.toString(2).padStart(b,"0")};
  }
  processed++;
 }
 return {h,L,pre:A.length,processed,tested};
}

function apply(h,w){
 const g=transition(h);let A=range(g[0].length);
 for(const b of w)A=[...new Set(A.map(x=>g[Number(b)][x]))];
 return A;
}

function lift(k,G,W){
 const g=transition(k),bits=2*k,P=G.slice(0,bits);
 const check=apply(k,G),s0=parseInt(P,2);
 if(check.length!==1||check[0]!==s0||!W.startsWith(P))throw Error("port mismatch");
 let out=G,s=s0;
 for(const q of W.slice(bits)+"0".repeat(bits)){
  const b=(g[0][s]&1)^Number(q);out+=b;s=g[b][s];
 }
 return out;
}
const G="1010001010000000101001100000",P=G.slice(0,12);
for(const r of [1,2]){
 const W=P+"01".repeat(5*r).slice(0,5*r-1),z=lift(6,G,W);
 console.log({r,len:z.length,rank:apply(6+r,z).length});
}
console.log(G.length,P,apply(6,G));

for(const [h,L] of [[4,18],[5,22],[6,26]]){const q=meet(h,L);if(q.word)throw Error("unexpected reset");console.log(q);}
for(const [h,w] of [[5,"01010101100110100000000"],[6,"110101010000000100000000000"]])
 if(apply(h,w).length!==1)throw Error("bad witness");
```
