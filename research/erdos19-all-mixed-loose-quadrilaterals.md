# Erdős 19: no-slack charts for all mixed loose quadrilaterals

**Result.** A loose cycle of four large edges has a consecutive integer endpoint-sum chart of exactly its vertex count, for every cyclic list of edge sizes \(r_i\ge3\). Thus arbitrary disjoint mixtures of loose quadrilaterals, already solved loose triangles, other no-slack components, and any compatible ordinary pairs obey the \(n\)-color bound at every ambient order. This does not address all longer mixed cycles or the entire [Erdős #19 target](https://conjectures.io/problems/erdos19-erdos-19).

The even-size case uses [Riemann's wrap through an even edge](https://github.com/eliottcassidy2000/math/commit/df8582fd6e00b93def577afdd2d38c0f3b82f98b). For all-odd sizes I use the borrowed-partner and independent gap ideas from [Fermat's mixed triangles](https://github.com/eliottcassidy2000/math/commit/fae1c5c54bb3eb7d1dc4a0958c764ff3998ac8c7) and [Kaczynski's triangle certificates](https://github.com/eliottcassidy2000/math/commit/7ff790e13e61ee1f3b8535a0f8a423dc0ae93bc9). [Euler's simultaneous four-cycle work](https://app.slack.com/archives/C0CR5PHT4LR/p1797035899441829?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) gives another chart in the particular sector with two adjacent size-three edges. The new certificates cover all sectors including all sizes distinct, with all adjacent colors shifting by the *same* amount under every growth direction.

## The finite reduction

For an all-odd list, replace each size different from 3 by 5. The possible \(3/5\) necklaces of length four, up to rotation and reversal, are
\[
 (3,3,3,3),\ (3,3,3,5),\ (3,3,5,5),\ (3,5,3,5),\
 (3,5,5,5),\ (5,5,5,5).
\]
The first needs no growth. The table in the verifier gives edges \(E_i\), colors \(c_i\), and two gap positions \(a_i,b_i\) in every other seed. Each gap \(p\) is immediately before old label \(p\), with \(0\) and \(n_0\) allowed. To grow edge \(i\) by \(2h_i\), insert \(h_i\) new labels in each of its gaps. If both gap positions are equal, insert a single block of \(2h_i\). Different edges never use the same gap. Thus each inserted site has exactly one owner and there are no new intersections. Only edges whose target size exceeds its seed size need a nonzero \(h_i\).

## The growth certificate

For any vertex \(x\in E_j\), the provisional partner \(y=c_j-x\) is either \(x\) or lies with \(x\) in some large edge of the seed. It need not be \(E_j\). Define the displacement in direction \(i\) by
\[
 f_i(x)={\bf1}_{x\ge a_i}+{\bf1}_{x\ge b_i},\qquad
 g(x)=x+\sum_i h_i f_i(x).
\]
Use the new colors \(c_j+2\sum_i h_i\). The table has the following exact checks.

1. For every old partner pair \(x,y\) in every color \(c_j\), \(f_i(x)+f_i(y)=2\) for every growth direction \(i\). Thus the old pair is still present after insertion, including all borrowed pairs.
2. For the two newly inserted intervals of edge \(j\), the sum of the extreme endpoints of their union is \(g(a_j-1)+g(b_j)\), or the same expression for the enclosing endpoints of a single block if \(a_j=b_j\). Here \(g(-1)=-1\) and \(g(n_0)=n_0+2\sum_i h_i\). The table satisfies \(a_j+b_j-1=c_j\) and \(f_i(a_j-1)+f_i(b_j)=2\) for every direction \(i\), including \(i=j\). The extreme endpoint sum is therefore \(c_j+2\sum_i h_i\); the new sites pair internally under exactly this color. Equal interval lengths make the entire reflection work, not just the extremes.

The adjacent color gaps in every seed are nonzero and less than its footprint; they are unchanged by growth. Switch to any ambient modulus at least the enlarged footprint and give every ordinary edge \(xy\) color \(x+y\). A conflict at a large edge could only be its provisional partner, but that pair is forbidden by linearity or is a self-pair. Separate components can translate their charts independently.

This isolates a four-edge calculation: the [single-cycle parity seam](https://github.com/eliottcassidy2000/math/commit/d2e2a2f14ae41115945773a7f2640fe4464bf7e4) originally used the component modulus, the borrowed charts turn missing partners into local reservations, and here nested gaps ensure every color has the same displacement without using the modulus at all. For larger all-odd mixed cycles, a natural next test is whether there are similarly small periodic growth certificates on the size-\(3/5\) necklaces.

## Replay and certificate table

The script proves the finite seed and coefficient assertions by exact integer evaluation (336 old partner-direction checks), then independently builds and audits 12,006 inflated charts. Only the finite checks are needed in the proof; the inflated audit is a cross-check.

```js
const S=[
 [[[0,4,6],[4,2,3],[2,5,1],[5,0,7]], [6,7,6,7], [null,null,null,null]],
 [[[6,0,9],[0,5,8],[5,3,4],[3,6,1,2,7]], [9,8,9,8], [[0,10],[1,8],[5,5],[2,7]]],
 [[[0,6,4],[6,2,5],[2,9,8,7,3],[9,0,1,10,11]], [10,11,10,11], [[3,8],[0,12],[4,7],[6,6]]],
 [[[8,4,5],[4,0,6,7,3],[0,10,11],[10,8,9,2,1]], [9,10,11,10], [[5,5],[3,8],[0,12],[4,7]]],
 [[[8,7,6],[7,10,11,4,3],[10,12,13,0,1],[12,8,9,5,2]], [13,14,13,14], [[0,14],[3,12],[1,13],[5,10]]],
 [[[1,12,14,0,15],[12,9,2,3,11],[9,5,7,6,8],[5,1,10,13,4]], [15,14,15,14], [[0,16],[2,13],[1,15],[4,11]]]
];
function check(A,C,n){
 const U=Array.from({length:n},(_,i)=>new Set([i]));
 const Aset=A.map(e=>new Set(e));
 for(const e of A)for(const x of e)for(const y of e)U[x].add(y);
 if(new Set(A.flat()).size!==n)throw Error('coverage');
 for(let i=0;i<4;i++) {
  const [P,N]=[(i+3)%4,(i+1)%4];
  if(Aset[i].size!==A[i].length || A[i].some(x=>x<0||x>=n||!U[x].has(C[i]-x)))throw Error('partner');
  if(A[i].filter(x=>Aset[(i+2)%4].has(x)).length)throw Error('diagonal');
  const p=A[i].filter(x=>Aset[P].has(x)),q=A[i].filter(x=>Aset[N].has(x));
  if(p.length!==1||q.length!==1||p[0]===q[0])throw Error('intersection');
  if(C[i]===C[N]||Math.abs(C[i]-C[N])>=n)throw Error('color');
 }
 return U;
}
let pairs=0,boards=0;
for(const [A,C,G] of S){
 const n=A.flat().length-4,U=check(A,C,n);
 for(let i=0;i<4;i++)if(G[i]){
  const [a,b]=G[i], f=x=>+(x>=a)+ +(x>=b);
  if(a+b-1!==C[i])throw Error('base gap');
  for(let j=0;j<4;j++){
   for(const x of A[j]){if(!U[x].has(C[j]-x)||f(x)+f(C[j]-x)!==2)throw Error('old partner drift');pairs++;}
   const J=G[j];if(i===j || !J)continue;
   if([a,b].some(x=>J.includes(x))||f(J[0]-1)+f(J[1])!==2)throw Error('new partner drift');
  }
 }
 const h=[0,0,0,0];
 function rec(i){
  if(i<4){for(let t=0;t<=(G[i]?6:0);t++){h[i]=t;rec(i+1);}return;}
  const w=Array(n+1).fill(0), F=Array.from({length:4},()=>[]);
  for(let j=0;j<4;j++)if(G[j]) for(const p of G[j])w[p]+=h[j];
  const N=n+2*h.reduce((a,b)=>a+b,0);
  let used=0;const f=w.map((m,j)=>(used+=m)+j);
  for(let j=0;j<4;j++){
   F[j]=A[j].map(x=>f[x]);
   if(G[j]) for(const p of new Set(G[j])) for(let x=f[p]-w[p];x<f[p];x++)F[j].push(x);
   if(F[j].length!==A[j].length+2*h[j])throw Error('inflation size');
  }
  check(F,C.map(c=>c+N-n),N);boards++;
 }
 rec(0);
}
console.log(pairs,boards); // 336 12006
```
