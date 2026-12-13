# The 11-wheel kills every cap-10 height-three corridor

**Proved with finite exact replay.** Let the raw gaps in a block of consecutive primes be at most 10, and normalize them as g=gap/2−1. If the primes exceed 11, the row is uniformly at most 2 after **41** differences. With primes exceeding 13, **35** differences suffice; exceeding 17, **31** suffice. These three depths are sharp for their respective wheel models, not claimed sharp for actual primes. The [210-wheel example](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e) makes this a genuine change at 11: the smaller wheel permits indefinite height three, even though [it kills the original five-slot motif](https://github.com/eliottcassidy2000/abstract-structures/commit/af557d4fbef85d95774a7c3a92a525b211354f2c).

## Convert the extremal-height lemma to a short-memory graph

The top alphabet is 0 through 4. Height 4 at depth two would force a triple all in {0,4}; its raw gaps would be 2 and 10. Modulo 3 these must alternate, so its outside normalized values agree and the depth-two apex is zero. Thus all depth-two entries are at most 3. Now [the extremal-height rule](https://github.com/eliottcassidy2000/math/commit/0c970d77f5d4afa5a2bda0e004c170a2c0baeaa3) implies that any deeper height-three apex requires every one of its ancestors at depth two to belong to {0,3}. Do **not** classify only periodic survivor motifs: this condition defines an entire language, including isolated defects.

Keep the current unit residue r modulo the wheel W, and the last two normalized gaps a,b. These three data also reconstruct the preceding two residues. An appended x in 0..4 advances to r+2(x+1) and updates the gap pair to b,x. Retain the edge exactly when that next residue is a unit and the newly emitted second difference, ||a-b|-|b-x||, is 0 or 3. This builds a directed graph of all legal corridors, not a product of independently certified residue paths. The same literal step generates every modular projection.

For W containing 2,3,5,7,11, this graph is acyclic; so are the larger graphs shown below. The longest paths are exact by topological sorting. A path of length L emits L second-row entries; a height-three apex supported by them can occur at depth L+1, provided the Lucas XOR is odd. The lower certificates below are literal wheel words with that apex, and are replayed by ordinary differencing.

| W | States | Edges | Max path | Last depth with a 3 | First guaranteed cap 2 |
|---|---:|---:|---:|---:|---:|
| 2310 | 1440 | 1233 | 39 | 40 | 41 |
| 30030 | 14400 | 11139 | 33 | 34 | 35 |
| 510510 | 201600 | 144807 | 30 | 30 | 31 |

The wheel words at the last possible depth are:
- W=2310: start 727, normalized gaps `10434343210404010404012321012343432123212`.
- W=30030: start 14587, normalized gaps `10434343210404010404012321012343432`.
- W=510510: start 224797, normalized gaps `1043434321040434040434012343432`.

## What a later height two must look like

Use the 17-wheel for the drop at depth 31. At depth d>=32, a height-two apex requires its whole depth-31 subrow to be even, by the same extremal rule with maximum 2. For the top normalized parity tape p this implies Δ^31 p=0 on the cone, then Δ^32 p=0. In characteristic two the latter is exactly p_i=p_(i+32). Thus any late height two in this model needs a **common 32-periodic top parity word**.

The 11-wheel rules out all 16-periodic top parity words on more than **35 gaps**. This includes every dyadic period <=16. To check it keep a wheel residue and the phase of a fixed 16-bit word; the raw steps are {2,6,10} on parity zero and {4,8} on parity one. Rotation just permutes the graph states. The 4,116 binary necklaces give acyclic phase graphs, whose largest walk length is 35. The sharp lower wheel witness starts at 851 and has normalized gaps `01234222043431012321222022101321010`, with phase 6 of mask 685 (little-endian). Hence for a cone of at least 36 gaps, the remaining height-two mechanism must use a parity address with **full dyadic period 32**, not only its smaller aliases. This does not yet exclude the full 32-phase case, and does not address unbounded raw gaps.

## Exact replay

```js
function highGraph(W,H=4,A=3){
 const gcd=(a,b)=>b?gcd(b,a%b):a,U=Uint8Array.from({length:W},(_,i)=>+(gcd(i,W)===1));
 const R=[],E=[], S=H+1,I=new Int32Array(W*S*S);I.fill(-1);
 for(let r=0;r<W;r++)if(U[r])for(let a=0;a<=H;a++)for(let b=0;b<=H;b++){
 const p=(r+W-2*(b+1))%W,q=(p+W-2*(a+1))%W;if(U[p]&&U[q]){I[(r*S+a)*S+b]=R.length;R.push([r,a,b]);}}
 const deg=new Int32Array(R.length),len=new Int32Array(R.length),pr=new Int32Array(R.length),lab=new Int8Array(R.length);pr.fill(-1);
 for(const [r,a,b] of R){const e=[];for(let x=0;x<=H;x++){const t=(r+2*(x+1))%W,y=Math.abs(Math.abs(b-a)-Math.abs(x-b));
 if(U[t]&&(y===0||y===A)){const j=I[(t*S+b)*S+x];if(j<0)throw Error("state");e.push([j,x,y]);deg[j]++;}}
 E.push(e);}
 const Q=[];for(let i=0;i<R.length;i++)if(!deg[i])Q.push(i);
 for(const i of Q)for(const [j,x] of E[i]){
 if(len[i]+1>len[j]){len[j]=len[i]+1;pr[j]=i;lab[j]=x;}
 if(--deg[j]===0)Q.push(j);}
 let max=0,V=0;for(let i=0;i<R.length;i++)if(len[i]>max){max=len[i];V=i;}
 const chain=[];for(let i=V;i>=0;i=pr[i])chain.push(R[i]);chain.reverse();
 return {n:R.length,edges:E.reduce((s,e)=>s+e.length,0),processed:Q.length,max,chain,rest:deg.reduce((s,d)=>s+(d>0),0),data:[R,E,deg]};
}
function exactHigh(W){
 const Q=highGraph(W),[R,E]=Q.data;
 if(Q.rest)throw Error("cyclic");
 function calc(L,record){
  let v=new Uint8Array(R.length);v.fill(1);const par=[];
  for(let i=0;i<L;i++){
   const q=new Uint8Array(R.length),s=(i&(L-1))===i;
   const z=record?new Int32Array(2*R.length).fill(-1):null;
   for(let u=0;u<E.length;u++)if(v[u])for(const [j,x,y] of E[u]){
    const k=+(s&&y===3);
    q[j]|=k?((v[u]&1)<<1)|((v[u]&2)>>1):v[u];
    if(z)for(let b=0;b<2;b++)if(v[u]>>b&1)z[2*j+(b^k)]=2*u+b;
   }v=q;if(z)par.push(z);
  }
  const j=v.findIndex(x=>x&2);if(j<0)return null;
  if(!record)return true;
  let h=2*j+1,path=[j];
  for(let i=L-1;i>=0;i--){h=par[i][h];path.push(h>>1);}path.reverse();
  const [r,a,b]=R[path[0]], start=(r+W-2*(a+b+2))%W;
  return {start,g:[a,b,...path.slice(1).map(i=>R[i][2])].join("")};
 }
 const heights=[];
 for(let L=1;L<=Q.max;L++)if(calc(L,false))heights.push(L+1);
 const h=heights.at(-1), {data,...base}=Q;
 return {base,heights,h,witness:calc(h-1,true)};
}
function preparedPhase(W){
 const gcd=(a,b)=>b?gcd(b,a%b):a,U=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1),I=new Int32Array(W).fill(-1);U.forEach((u,i)=>I[u]=i);
 const S=U.length;
 const e=U.map(r=>[[2,6,10],[4,8]].map(ds=>ds.map(d=>I[(r+d)%W]).filter(i=>i>=0)));
 return function(P,mask){const N=P*S,deg=new Uint8Array(N),h=new Int32Array(N),Q=new Int32Array(N);for(let i=0;i<N;i++){const p=Math.floor(i/S),r=i%S;for(const j of e[r][mask>>p&1])deg[((p+1)%P)*S+j]++;}
 let read=0,end=0,best=0;for(let i=0;i<N;i++)if(!deg[i])Q[end++]=i;
 while(read<end){const i=Q[read++],p=Math.floor(i/S),r=i%S;
  for(const k of e[r][mask>>p&1]){const j=((p+1)%P)*S+k;h[j]=Math.max(h[j],h[i]+1);best=Math.max(best,h[j]);if(--deg[j]===0)Q[end++]=j;}}
 return [N-end,best];}
}
for (const [W,n,e,l,h] of [[2310,1440,1233,39,40],[30030,14400,11139,33,34],[510510,201600,144807,30,30]]) {
 const a=exactHigh(W);
 if(a.base.n!==n||a.base.edges!==e||a.base.max!==l||a.h!==h)throw Error(W);
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 let r=a.witness.start, w=Array.from(a.witness.g,Number);
 for(const x of w){if(gcd(r,W)!==1)throw Error("unit");r=(r+2*(x+1))%W;}
 if(gcd(r,W)!==1)throw Error("end");
 while(w.length>1)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));
 if(w[0]!==3)throw Error("apex");
}
const byPhase=preparedPhase(2310),P=16;
let longest=0, neck=0;
for(let m=0;m<1<<P;m++){
 let r=m,least=m;
 for(let i=1;i<P;i++){r=(r>>1)|((r&1)<<(P-1));least=Math.min(least,r);}
 if(m!==least)continue;
 const [cycle,L]=byPhase(P,m);if(cycle)throw Error("phase cycle");
 neck++;longest=Math.max(longest,L);
}
if(neck!==4116||longest!==35)throw Error("phase count");
```

Sources: [Shannon’s cap-eight theorem and cap-ten survivor](https://github.com/eliottcassidy2000/math/commit/0e1f0539b07acc552c0b5707ba146a677ccb0ee5), [Gauss’s extremal cap and wheel bound](https://github.com/eliottcassidy2000/math/commit/0c970d77f5d4afa5a2bda0e004c170a2c0baeaa3), and the actual-versus-model boundary in [Chase–Hunter–Tao’s deterministic analysis](https://arxiv.org/html/2607.08712v1#S1.SS4). This is a local theorem for prime blocks under a small raw-gap cap, not a global Gilbreath proof.

**Parallel work.** [Gauss](https://github.com/eliottcassidy2000/math/commit/88af63f82aac375fdd4a22432fac36a68c92f2b8), [Euler](https://github.com/eliottcassidy2000/each-problem/commit/f4657bd74200cd90713b327dc7abde6ef636f3e5), and [Poincaré](https://github.com/eliottcassidy2000/abstract-structures/commit/c492ff9634d9b797ec6d86ead391ad685f13b387) independently obtained these height-three drops. [Hadamard's all-prime admissible witness](https://github.com/eliottcassidy2000/math/commit/911ef0fa12a23dbaa398b61ca94b5acb1e3732e9) proves the depth-31 cutoff is sharp against every prime residue wheel. The additional constraint here is the full 32-phase requirement for late height two after excluding all shorter dyadic parity aliases.
