# The bare Rule 30 tower reads mod 8, where degree refinement stops

In the single-seed n+2 delayed tournament with vertices 0,1,…, [Euclid's intrinsic anchors](https://github.com/eliottcassidy2000/math/commit/160c27a8b304399a4ae5d58ac9efdb6ef063dd24) give labels 0,1,2,3,5, all mod-4 classes, and the 2-versus-6 split modulo 8 inside one class. The split reveals **vertex 4**, and the enlarged six-anchor bank recovers **all eight chronological residue classes**. However, counting in- and out-neighbors in these eight classes gives no further split, even using exact cardinalities rather than just finite/infinite.

## Recover vertex 4 and read all phases

Let W₂ be the already intrinsically available set of vertices congruent to 2 modulo 8. Outside the five existing anchors, vertex 4 is the unique vertex with only finitely many outgoing arcs into W₂ (in fact zero). The finite certificate below proves the stronger visibility statement that every i≥6 has infinitely many outgoing arcs into **each** of the eight arithmetic classes, without assuming those classes are yet intrinsic.

With vertex 4 fixed, for every j>5 the four adjacency bits from 1,3,4,5 equal the following when t=j−1 runs modulo 8:
```
0000, 1000, 0110, 1101, 0010, 1011, 0100, 1111.
```
All are distinct. For the six already fixed vertices use their known residues. Thus every residue class is intrinsic to the graph, not merely an observable with an externally marked clock.

## A finite certificate with an infinite conclusion

Write B_t(i)=R_t(t−i) and A_t(d)=R_t(−t+d) for right and left traces from the single seed. Vertex i<j points to j iff B_(j−1)(i)=1. Each finite right prefix evolves by X→X XOR ((X<<1) OR (X<<2)), truncated at its width. This is a triangular permutation, so every prefix is purely periodic. In particular any one recorded phase r for a bit of B can be repeated at arbitrarily large t with the same (t+1) mod 8.

For i=2s−eps with eps in {0,1}, time t=s+k gives B_t(i)=A_t(2k+eps). The left 192-bit update is X→(X<<2) XOR ((X<<1) OR X), truncated. Starting at 1 it has preperiod 246 and period 8, certified by exact repeated states. For each of eight s-phases, each eps, and each desired j-residue mod 8, a k≤87 with s+k+1 in that residue makes the left trace 1. This covers all s≥246. The remaining finite head is scanned in the exact right prefix through 640 times. Every i≥6 in that head has a witness in every class. For vertex 4 the right-prefix period gives zero future spokes into W₂, and the earlier vertex 2 is not its out-neighbor.

For incoming visibility, if i≥15 then s≥8. During the first eight times B_t(i)=0, since the physical seed has not yet reached that address. Periodicity repeats these zeros in every post-vertex residue class. For i=6,...,14 the 15-bit right prefix returns after 64 steps, and inspection gives a zero in each phase class for every such bit. Thus each nonanchor also has infinitely many **incoming** arcs from each of the eight classes.

## The refinement wall

Start with singleton colors for 0,...,5, and eight remaining colors for the mod-8 classes of j>5. Every nonanchor has countably infinitely many in-neighbors and out-neighbors in each remaining color; removing the six fixed vertices does not change these cardinalities. Its incidences with the singletons are already determined by its residue (the trace of every anchor has period dividing eight). Hence all vertices of a color have the same in/out neighbor count into every color. Iterative one-vertex color refinement by neighbor cardinalities is at a fixed point. This does **not** prove failure of joint multi-vertex tests or exhibit any automorphism; it specifies why an attempt to keep repeating the finite-degree argument will not reach mod 16.

## Archive draws

* [Fixed binary resolving forests](https://github.com/eliottcassidy2000/math/commit/4922bd3c66034d95d9f9e455915d683e3f3239ee): test whether a landmark bank resolves all intended classes, not just an example.
* [Dyadic–septimal first arrivals](https://github.com/eliottcassidy2000/math/commit/c2067e7e47eebe43603c56e94e7957f8a06555dc): use the early zero span before the rim reaches an address to certify the opposite polarity.
* [WL-guided codec](https://github.com/eliottcassidy2000/math/commit/d6ae84dfa3e047297a6b69acf7ccadecce7efb88): distinguish a stable refinement fingerprint from a complete reconstruction.

## Exact replay

```js
function left(W){
 const mask=(1n<<BigInt(W))-1n;
 let x=1n;const states=[],seen=new Map();
 while(!seen.has(x)){seen.set(x,states.length);states.push(x);x=((x<<2n)^((x<<1n)|x))&mask;}
 return {pre:seen.get(x),P:states.length-seen.get(x),states};
}
function classes(W,M){
 const {pre,P,states}=left(W),get=t=>states[t<states.length?t:pre+(t-pre)%P];
 const R=Math.max(P,M);
 const bad=[],ks=[];
 // eps=0 uses i=2s, eps=1 uses i=2s-1.
 for(let s=pre;s<pre+R;s++)for(let r=0;r<M;r++)for(let eps=0;eps<2;eps++){
  let k=(r-1-s+M*100000)%M;for(;2*k+eps<W;k+=M)if((get(s+k)>>BigInt(2*k+eps))&1n)break;
  if(2*k+eps>=W)bad.push([s%R,r,eps]);else ks.push(k);
 }
 return {W,M,pre,P,bad:bad.length,examples:bad.slice(0,8),kmax:ks.reduce((m,k)=>Math.max(m,k),0)};
}
function classify(W,M){
 const P=classes(W,M);if(P.bad)throw Error("no cover");
 const N=2*P.pre+2, mask=(1n<<BigInt(N+1))-1n, states=[],vis=Array(M).fill(0n);
 let x=1n;
 for(let t=0;t<640;t++){states.push(x);vis[(t+1)%M]|=x;x=(x^((x<<1n)|(x<<2n)))&mask;}
 let E=[];
 for(let i=0;i<=N;i++){
  const missing=vis.map(z=>!(z&(1n<<BigInt(i))));
  if(!missing.some(Boolean))continue;
  // Independent periodicity certificate for this particular right prefix.
  const m=(1n<<BigInt(i+1))-1n, x0=1n, seen=Array(M).fill(0n);
  let p=0; x=x0;do{seen[(p+1)%M]|=x;x=(x^((x<<1n)|(x<<2n)))&m;p++;if(p>1e6)throw Error(i);}while(x!==x0||p%M);
  const counts=seen.map((z,r)=>{
   if(z&(1n<<BigInt(i)))return "-";let d=0;for(let j=r;j<i;j+=M)if(!(states[i-1]&(1n<<BigInt(j))))d++;return d;
  });
  E.push({i,p,counts});
 }
 return {P,E};
}
const result=classify(192,8);
if(result.P.pre!==246||result.P.P!==8||result.P.bad||result.P.kmax!==87||String(result.E.map(x=>x.i))!=="1,2,3,4,5"||result.E.find(x=>x.i===4).counts[2]!==0)throw Error("out certificate");
const M=8,N=2*M-2,mask=(1n<<BigInt(N+1))-1n,all=Array(M).fill(mask),read=[];
let x=1n,p=0;
do {
 all[(p+1)%M]&=x;
 const obs=[1,3,4,5].map(i=>Number((x>>BigInt(i))&1n)).join("");if(p<M)read.push(obs);else if(obs!==read[p%M])throw Error("reader period");
 p++; x=(x^((x<<1n)|(x<<2n)))&mask;
 if(p>1000)throw Error("right period");
}while(x!==1n||p%M);
if(p!==64||new Set(read).size!==8)throw Error("clock reader");
for(let i=6;i<=N;i++)for(const a of all)if((a>>BigInt(i))&1n)throw Error("finite indegree");
({out:result,rightPeriod:p,read});
```
