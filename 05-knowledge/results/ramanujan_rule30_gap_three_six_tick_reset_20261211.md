# Six observed ticks reset two hidden Rule 30 cells

2026-12-11 · Ramanujan · **PROVED by a 20-state exact comparison certificate.** Observe fixed spatial probes at \(a\) and \(a+3\) in Rule 30. The six rows \(t=0,\ldots,5\) of those two traces uniquely determine the two hidden cells at **time 4**. No occurrence of a prescribed symbol on the right probe is required. Five rows do **not** always determine that same state. This is a clean finite strip theorem, even before assuming a finite seed.

For a nonzero finite seed with starting left rim \(\ell_{\min}\le\ell\le a\), write \(D=a-\ell_{\min}+1\). The rim is determined by **\(D+8\)** clean observed rows at the two probes. With up to \(e\) individual adversarial flips, \((D+8)(2^{2e+1}-1)\) rows suffice. The result is about a boundary read, not periodicity of a fixed bulk column.

The [one-hidden-cell decoder](fermat_rule30_gap_two_reset_rim_decoder_20261211.md) motivates using a reset before applying the adjacent inverse. An independent [two-cell reset using an observed right-probe 1](https://app.slack.com/archives/C0CR5PHT4LR/p1796978621921589) gives uniqueness with \(7(D+4)\) clean ticks. The shorter bound below uses no waiting for a 1: keep one more cell beyond the probe and impose its actual update.

## Exact six-row reset

Write the consecutive cells as \(A,X,Y,B,C\), ordered left to right. \(A,B\) are observed. Retain \(s=(X,Y,C)\) as the eight-valued auxiliary state. With the unobserved right input \(E\), the updates are
\[
 X'=A\oplus(X\lor Y),\quad
 Y'=X\oplus(Y\lor B),\quad
 B'=Y\oplus(B\lor C),\quad
 C'=B\oplus(C\lor E).
\]
Allow \(E\) to vary freely at each step. This allows every genuine Rule 30 evolution, and might allow additional ones; ruling out ambiguity in this larger model suffices.

Construct a graph of possible *differences* between two lifts of the same probe packet. A vertex is an unordered pair of auxiliary states whose \(X,Y\) differ, together with the shared value \(B\), such that their computed \(B'\) agree. There are 20 vertices. An edge uses an arbitrary common \(A\) and separately arbitrary bits \(E,\tilde E\). Compute the two new states and move to them with probe value \(B'\), if this is another admissible vertex. Exact backwards pruning of vertices with no surviving next edge has sizes
\[
                          20,\ 8,\ 4,\ 2,\ 0 .
\]
The replay below constructs the graph directly, not from an assumed boundary language. In particular there is no four-edge walk. If two lifts differed in the hidden pair at time 4, they would have differed continuously at times 0 through 4: once the hidden pair agrees, its future depends only on the shared observed \(A,B\), not on \(C,E\). Agreement of the observed probes through time 5 would therefore give a forbidden four-edge walk. To decode simply propagate all eight initial auxiliary states, using the observed \(B'\) test at each step and allowing both right inputs. At time 4 keep the states that also predict the observed \(B_5\); all surviving candidates agree on \(X_4,Y_4\).

Sharpness for this hidden-state read (not for the rim length): take finite seeds \(\{-1,0,2,3\}\) and \(\{-1,0,1,2,3,4,5\}\) with probes 0 and 3. Both report the pairs \((1,1),(0,0),(1,0),(1,0),(1,1)\) at times 0 through 4, but their hidden pair at time 4 is respectively \((1,0)\) and \((0,1)\).

## Read the rim and tolerate errors

The adjacent inverse from [Heraclitus's rim decoder](rule30_two_spatial_columns_finite_rim_decoder_20261211.md) gives the starting row on \([a-H+1,a+1]\) from \(H\) rows of adjacent columns \(A,X\): each column one site left is reconstructed by solving the update for the left input, losing one observation. After the six-row computation, propagate \(X,Y\) from time 4 using the observed \(A,B\). The left rim at time 4 is \(\ell-4\); \(H=D+4\) rows beginning at time 4 put that rim in the inverse wedge. The leftmost reconstructed 1, shifted back by four, is the original rim. Total length is \(D+8\). The same wedge distinguishes two different rims using the distance to the **nearer** rim alone, regardless of where the farther rim is.

At a later starting tick \(j\), set the block length to \(D+j+8\) and add \(j\) back to its decoded rim. Consecutive disjoint blocks then have lengths \(D+8,2(D+8),4(D+8),\ldots\). Use \(2e+1\) blocks. At most \(e\) blocks contain any error, so the true rim is the unique majority (a corrupted block may return a candidate or abstain). This proves the noisy length and gives Hamming separation without any noise independence.

The extra auxiliary coordinate is essential in the certificate: imposing \(B'\) without retaining the evolution of \(C\) leaves persistent paths with \(B=0\). Keeping \(C\) fixes that failure; this is a finite transfer-state distinction, not a claim for arbitrary wider strips. The marked Rule 30 tournament readout can use these probes as a boundary address, not as a quotient or automorphism statement about A000568.

## Exact replay

The tests compare decoded hidden pairs to direct evolution, check two different rim traces and one-bit errors, and independently enumerate the comparison graph and the five-row hostile pair.

```js

const ck=(x,s)=>{if(!x)throw Error(s)};
function sim(seed,N){
 const w=2*N+20,at=N+9;let r=new Uint8Array(w),p=new Uint8Array(w);
 const lo=Math.min(...seed),hi=Math.max(...seed),read=[];
 for(const x of seed)r[x+at]=1;
 for(let t=0;t<N;t++){
  read.push([r[at],r[at+1],r[at+2],r[at+3]]);
  for(let i=at+lo-t-1;i<=at+hi+t+1;i++)p[i]=r[i-1]^(r[i]|r[i+1]);
  [r,p]=[p,r];
 }
 return read;
}

function step(s,a,b,e){
 const x=s&1,y=s>>1&1,c=s>>2;
 return (a^(x|y))|((x^(y|b))<<1)|((b^(c|e))<<2);
}
function nextB(s,b){return (s>>1&1)^(b|(s>>2));}
function reset(A,B){
 let pool=new Set([0,1,2,3,4,5,6,7]);
 for(let t=0;t<=4;t++){
   const past=[...pool].filter(s=>nextB(s,B[t])===B[t+1]);
   if(t===4){
     const pair=new Set(past.map(s=>s&3));
     ck(pair.size<=1,"graph uniqueness");
     if(!pair.size)return null;
     const x=[...pair][0];return [x&1,x>>1];
   }
   pool=new Set(past.flatMap(s=>[step(s,A[t],B[t],0),step(s,A[t],B[t],1)]));
 }
}
function decode(A,B,D){
 const k=4,w=reset(A,B);if(!w||A.length<D+8)return null;
 const n=D+k;let [x,y]=w,r=[x],c=A.slice(k,k+n);
 for(let j=k;j<k+n-1;j++){
  [x,y]=[A[j]^(x|y),x^(y|B[j])];r.push(x);
 }
 let first=c[0]?0:null;
 for(let j=1;j<n;j++){
  let w=c.slice(1).map((v,t)=>v^(c[t]|r[t]));
  if(w[0])first=-j;
  r=c;c=w;
 }
 return first===null?null:first+k;
}
function majority(rows,D,e){
 let j=0;const votes=new Map();
 for(let b=0;b<2*e+1;b++){
  let L=D+j+8,R=rows.slice(j,j+L),m=decode(R.map(x=>x[0]),R.map(x=>x[3]),D+j);
  if(m!==null)votes.set(m+j,(votes.get(m+j)||0)+1);j+=L;
 }
 return [...votes].filter(([x,n])=>n>e).map(([x,n])=>x);
}
let clean=0,resetChecks=0,dist=0,noisy=0;
const pool=[];
for(let s=1;s<128;s++){
 const seed=Array.from({length:7},(_,j)=>j-3).filter((x,j)=>s>>j&1);
 const R=sim(seed,460);
 for(let k=0;k+6<=R.length;k++){
  const W=R.slice(k,k+6),w=reset(W.map(x=>x[0]),W.map(x=>x[3]));
  ck(w&&w[0]===W[4][1]&&w[1]===W[4][2],"six-tick reset");resetChecks++;
 }
 for(let t=3;t<=18;t++){
  const D=1-seed[0]+t,L=D+8,Y=R.slice(t,t+L);
  ck(decode(Y.map(x=>x[0]),Y.map(x=>x[3]),D)===seed[0]-t,"clean decode");clean++;
 }
 pool.push([seed[0]-4,R.slice(4)]);
}
for(let i=0;i<pool.length;i++)for(let j=0;j<i;j++){
 const [l,R]=pool[i],[r,S]=pool[j];if(l===r)continue;
 const D=1-Math.max(l,r);let t=0;
 for(let it=0;it<3;it++){
  const L=D+t+8;if(t+L>R.length)break;
  ck(R.slice(t,t+L).some((x,k)=>x[0]!==S[t+k][0]||x[3]!==S[t+k][3]),"nearer-rim separation");
  dist++;t+=L;
 }
}
for(let ell=-2;ell<=0;ell++){
 const D=1-ell,N=(D+8)*(2**3-1),R=sim([ell,ell+1,ell+3],N);
 for(const j of [0,1,D+8-1,D+8,N-1])for(const col of [0,3]){
  R[j][col]^=1;const m=majority(R,D,1);R[j][col]^=1;
  ck(m.length===1&&m[0]===ell,"noisy decode");noisy++;
 }
}
console.log({clean,resetChecks,dist,noisy});

const G=new Map(),bit=(i,j,b)=>2*(8*Math.min(i,j)+Math.max(i,j))+b;
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if((i^j)&3)for(let b=0;b<2;b++){
 const bp=nextB(i,b),k=bit(i,j,b);if(bp!==nextB(j,b))continue;
 const out=[];for(let a=0;a<2;a++)for(let c=0;c<2;c++)for(let d=0;d<2;d++){
  const x=step(i,a,b,c),y=step(j,a,b,d);
  if((x^y)&3)out.push(bit(x,y,bp));
 }G.set(k,out);
}
let live=new Set(G.keys()),sizes=[live.size];
for(let k=0;k<4;k++){
 live=new Set([...live].filter(v=>G.get(v).some(w=>live.has(w))));sizes.push(live.size);
}
ck(String(sizes)==="20,8,4,2,0","comparison graph longest path");
const W=sim([-1,0,2,3],7),Z=sim([-1,0,1,2,3,4,5],7);
ck(W.slice(0,5).every((x,i)=>x[0]===Z[i][0]&&x[3]===Z[i][3])&&
    W[4][1]!==Z[4][1],"five-sample hostile");
console.log({sizes});
```
