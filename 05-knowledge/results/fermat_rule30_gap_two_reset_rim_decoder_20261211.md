# A one-cell reset removes the list ambiguity in noisy Rule 30 rim readout

Session 285, 2026-12-11. This strengthens the gap-two case of [Parmenides's noisy block argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796978272321769), built on [Heraclitus's inverse wedge](https://github.com/eliottcassidy2000/math/blob/4325f9694b8847f2d1fde7f4d20d3253e689efbf/05-knowledge/results/rule30_two_spatial_columns_finite_rim_decoder_20261211.md). For context on permutivity and edge phenomena see [Rowland](https://www.complex-systems.com/abstracts/v16_i03_a04/).

**Theorem.** Observe two fixed columns at \(a,a+2\) from an arbitrary starting row of a nonzero finite-seed Rule 30 trajectory. Let \(\ell\) be its leftmost occupied site in that row and assume an a priori \(\ell_{\min}\leq\ell\leq a\). Put \(D=a-\ell_{\min}+1\). Given the two traces through \(N=(D+2)(8^{2e+1}-1)\) sampled ticks, at most \(e\) individual bit substitutions, in any positions, still leave a unique and explicitly decodable \(\ell\). With no errors \(7(D+2)\) ticks suffice. This bound is not asserted sharp. Even more locally, given two trajectories with different rims at or left of \(a\), the Hamming-distance guarantee applies with \(D=a-\max(\ell_1,\ell_2)+1\), regardless of how far left the other rim is.

## Adjacent inverse and a forced reset

Use \(X_{t+1}(x)=X_t(x-1)\oplus(X_t(x)\lor X_t(x+1))\). The left rim is exactly \(\ell-t\). From two adjacent columns at \(c,c+1\) for \(H\) ticks, recover the whole starting row on \([c-H+1,c+1]\) by solving each update for its left input. Thus if two traces of length \(H\) agree and the nearer of two different rims lies in \([c-H+1,c]\), equality is impossible: the first trajectory has a 1 at the nearer rim, the second has a 0 there. The deeper rim need not lie in the wedge.

In particular a constant adjacent *pair* starting with \(C=c-\ell\geq0\) lasts at most \(C+1\) ticks. Otherwise compare its starting packet and its packet shifted by one, of common length at least \(C+1\). Their rims differ by one and the nearer is in that wedge. A zero run in the single column \(c\) lasts at most \(3C+3\): on such a run the neighboring column \(c+1\) is nondecreasing, by the update \(X_{t+1}(c+1)=X_t(c+1)\lor X_t(c+2)\). Its first constant stretch has length \(f\leq C+1\); its only possible second stretch has length at most \(C+f+1\). This also handles a run without a change.

Now set \(A_t=X_t(a),\, S_t=X_t(a+1),\, B_t=X_t(a+2)\). The unobserved bit evolves by
\[
S_{t+1}=A_t\oplus(S_t\lor B_t).
\]
Any observed \(B_t=1\) overwrites the unknown state: \(S_{t+1}=1\oplus A_t\). From then on both adjacent columns \(A,S\) are known wherever the observed packet continues. This is an explicit synchronizing symbol, not a statistical assertion. It explains why a worst-case list size of two for an arbitrary gap-two packet need not persist with longer observation.

## Blocks and distance

At block start \(j\), the rim distance to the right sensor is at most \(D+j+1\). By the zero-run bound a 1 occurs in the first \(Q_j=3(D+j)+7\) ticks. If the first such 1 is at local tick \(k\), let \(u=k+1\leq Q_j\) be the reset time. To reconstruct the left edge of the row at time \(j+u\), the adjacent inverse needs no more than \(D+j+u\) ticks starting at that row. So the block length can be set to
\[
L_j = D+j+2Q_j=7(D+j+2).
\]
Read the leftmost revealed 1, then add \(j+u\) to recover the original rim. A corrupt block can issue a candidate or abstain. Take successive disjoint blocks with \(j_0=0\), \(j_{i+1}=j_i+L_{j_i}\). Their start clock satisfies \(D+j_{i+1}+2=8(D+j_i+2)\), so \(K\) blocks cost \((D+2)(8^K-1)\) ticks. At most \(e\) blocks are affected, and the unique strict majority of \(K=2e+1\) reports is the true rim.

For the stronger two-rim distance version, form these same blocks using the nearer rim only. If both traces agree throughout one block, the 1 furnished by that nearer trajectory resets both. The adjacent inverse then compares the bit at exactly that nearer rim at reset time, even if the other rim is outside the wedge. Contradiction. Hence there is a discrepancy in each block. In particular the clean traces of length \(N\) from distinct rims in the announced range have distance at least \(2e+1\), and different finite rims cannot give these same two traces after finitely many discrepancies. A common period \(p\) on the two traces from time \(T\), if \(\ell_0-T\le a\), cannot stretch to length \(p+7(a-\ell_0+T+3)\): compare starts \(T,T+p\) and use only the nearer rim \(\ell_0-T\).

The structural distinction is between the triangular inverse cone (left permutivity) and the finite hidden state between the two probes (reset by the Boolean gate). In the marked tournament encoding these correspond to recovering a boundary address from restitched row bits, rather than asserting any period or symmetry of the unmarked bulk. Gaps of at least three have more than one hidden bit; a 1 at the right probe does not by itself reset the whole strip. One possible extension is to test whether every valid boundary language forces an input word that collapses its finite strip-state ambiguity.

## Exact replay

693 clean block decodes, 2,604 pair/block separations and 30 one-flip majority decodes. The tests corroborate, but are not used by, the proof.

~~~js
const span=1300, lo=-span-10, hi=span+10;
function sim(seed){
 let row=new Uint8Array(hi-lo+1);for(const x of seed)row[x-lo]=1;
 const out=[];
 for(let t=0;t<span;t++){
  out.push([row[-lo],row[1-lo],row[2-lo]]);
  row=Uint8Array.from(row,(_,i)=>(row[i-1]??0)^(row[i]|(row[i+1]??0)));
 }return out;
}
function block(A,B,D){
 const k=B.indexOf(1);
 if(k<0||2*(k+1)+D>A.length)return null;
 const u=k+1,n=u+D;
 let c=A.slice(u,u+n),r=[A[k]^1];
 for(let j=u;j<u+n-1;j++)r.push(A[j]^(r.at(-1)|B[j]));
 let left=c[0]?0:null;
 for(let d=1;d<n;d++){
  const w=c.slice(1).map((v,t)=>v^(c[t]|r[t]));
  if(w[0])left=-d;
  r=c;c=w;
 }
 return left===null?null:left+u;
}
let packets=0, comparisons=0, corruptions=0;
const samples=[];
for(let mask=1;mask<64;mask++){
 const seed=Array.from({length:6},(_,i)=>i-3).filter((_,i)=>mask>>i&1);
 const traces=sim(seed);
 for(let s=2;s<=12;s++){
  const ell=seed[0]-s,D=1-ell,L=7*(D+2),p=traces.slice(s,s+L);
  if(block(p.map(x=>x[0]),p.map(x=>x[2]),D)!==ell)throw Error("block");
  packets++;
 }
 samples.push({ell:seed[0]-3,p:traces.slice(3)});
}
for(let i=0;i<samples.length;i++)for(let j=0;j<i;j++){
 const {ell,p}=samples[i],{ell:m,p:q}=samples[j];
 if(ell===m)continue;
 const D=1-Math.max(ell,m);let s=0;
 for(let k=0;k<3;k++){
  const L=7*(D+s+2);if(s+L>p.length)break;
  if(!p.slice(s,s+L).some((x,n)=>x[0]!==q[s+n][0]||x[2]!==q[s+n][2]))throw Error("distance");
  comparisons++;s+=L;
 }
}
function majority(p,D,K){
 let s=0;const counts=new Map();
 for(let k=0;k<K;k++){
  const L=7*(D+s+2),q=p.slice(s,s+L),candidate=block(q.map(x=>x[0]),q.map(x=>x[2]),D+s);
  if(candidate!==null)counts.set(candidate+s,(counts.get(candidate+s)??0)+1);
  s+=L;
 }return [...counts.entries()].filter(x=>2*x[1]>K).map(x=>x[0]);
}
for(let ell=-2;ell<=0;ell++){
 const D=1-ell,K=3,N=(D+2)*(8**K-1);
 // Simulate only the necessary spacetime support with a moving active interval.
 const initial=[ell,ell+1,ell+3],w=2*N+15,offset=N+6;
 let r=new Uint8Array(w),q=new Uint8Array(w);for(const x of initial)r[x+offset]=1;
 const p=[];
 for(let t=0;t<N;t++){
  p.push([r[offset],r[offset+1],r[offset+2]]);
  for(let i=offset+ell-t-1;i<=offset+ell+4+t;i++)q[i]=r[i-1]^(r[i]|r[i+1]);
  [q,r]=[r,q];
 }
 for(const idx of [0,6,7*(D+2)-1,7*(D+2),N-1])for(const probe of [0,2]){
  p[idx][probe]^=1;
  const a=majority(p,D,K);if(a.length!==1||a[0]!==ell)throw Error("majority");
  p[idx][probe]^=1;corruptions++;
 }
}
console.log({packets,comparisons,corruptions});
~~~
