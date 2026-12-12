# The Rule 30 fold already has factorial-scale Hamilton growth

2026-12-12. Let \(H_t\) be the ordinary directed Hamiltonian-path count of the physical single-seed Rule 30 tournament on \(-t,\ldots,t\). Then
\[
 \log_2 H_t\ \ge\ t\log_2 t-t\log_2\log_2 t-O(t).
\]
In particular \(\liminf \log_2 H_t/(t\log_2 t)\ge1\). The trivial factorial upper bound gives limsup at most 2. No matching upper bound, positive-integer Collatz result, or center-column randomness result is claimed. This supersedes the \(\sqrt t\log t\) lower bounds from [Littlewood](https://github.com/eliottcassidy2000/math/commit/a7e3671f4f4fb259215d57a5c663fc5a477649cc) and [the dense-witness triangles](euclid_rule30_growth_dense_sparse_witnesses_20261212.md).

## Long cycles instead of triangles

Put \(L=\lfloor t/\log_2t\rfloor\), \(k=\lfloor\sqrt L/4\rfloor\), \(M=4k+2\). On either wing reserve the small vertices of radius at most \(M\) as potential anchors. Take the next \(L\) radii as the early band, the final \(L\) radii as the late band, and let the interior be all the radii between. The interior has \(N=t-M-2L\) sites on each wing.

Use Littlewood's two run bounds: each block of \(\lceil a/2\rceil+1\) times contains both bits of the right rim column \(B_s(a)=R_s(s-a)\), and each block of \(j+1\) times (at times at least 2) is mixed in at least one of the left rim columns \(A_s(2j+1),A_s(2j+2)\), where \(A_s(b)=R_s(-s+b)\).

* **Positive interior.** For each of the \(k\) small negative anchors \(-a\), choose an early radius \(p\) with \(B_p(a)=1\) and a late radius \(q\) with \(B_q(a)=0\). Each required bit has at least \(\lfloor L/(\lceil k/2\rceil+1)\rfloor\ge k\) choices in its band for large \(t\). Make the \(p\)'s and the \(q\)'s distinct by greedy choice. The cycle \(-a\to+p\to+q\to-a\) remains a cycle when any subset of positive interior vertices is inserted in increasing order between \(+p\) and \(+q\). It is odd exactly when the number inserted is even.
* **Negative interior.** For each \(j=1,\ldots,k\), in the early band choose one column \(b_j\in\{2j+1,2j+2\}\) mixed in at least half the blocks of \(j+1\) times, and choose an early witness \(p\) where its bit is 1. Independently use pair index \(j+k\) and the late band to choose \(d_j\in\{2(j+k)+1,2(j+k)+2\}\) and a late witness \(q\) where its bit is 0. Each early or late witness has at least \(\lceil\lfloor L/(2k+1)\rfloor/2\rceil\ge k\) candidate sites. Again choose distinct witnesses on each side. The small anchor order is \(+b_j\to+d_j\) because \(b_j<d_j\). The directed cycle is
  \[
   -q\to-p\to+b_j\to+d_j\to-q.
  \]
  Put any subset of negative interior vertices between \(-q\) and \(-p\) in signed increasing order. This makes an odd cycle exactly when the number inserted is odd.

The second anchor in the negative-interior bank is important. It avoids needing the **same** left rim column to be mixed on both sides of the common interior. All \(2k\) cycle skeletons are disjoint because each bank uses only small anchors on the opposite wing and all other vertices are past radius \(M\).

## Assign the interiors independently

On each wing discard at most one interior vertex so that its population \(N'\) has the required total parity (even for the positive interior and \(k\bmod2\) for the negative interior). Reserve \(k\) sites. Assign each of the other \(N'-k\) sites freely to one of the \(k\) cycles that span that wing’s interior. For each cycle of the wrong parity, give it one reserved site; put the leftover reserved sites, an even number, into the first cycle. A deterministic ordering of these corrections makes the map injective because the final cycle collection explicitly identifies the assignment of every free site. Thus the two interiors give at least \(k^{N'_R+N'_L-2k}\) distinct odd-cycle collections.

Each collection contributes \(2^{2k}\) to the [odd-cycle expansion of the Hamiltonian-path count](https://arxiv.org/abs/2307.05569). As \(\log_2k=\tfrac12\log_2 t-\tfrac12\log_2\log_2 t-O(1)\) and \(N'_R+N'_L-2k=2t-O(t/\log t)\), the asserted estimate follows.

## Exact finite control

At \(t=65{,}536\), the two rim replays give 16 disjoint skeletons per wing with \(N'_R=N'_L=57{,}278\). Their parity-corrected assignments alone prove \(H_{65536}\ge2^{458128}\). The following code independently scans the promised endpoint bits and verifies the distinct endpoint and anchor choices. It does not enumerate the cycles or estimate the logarithm of \(H_t\) numerically: \(k=16\), so the displayed exponent is an integer.

~~~js
const t=65536,L=Math.floor(t/Math.log2(t)),k=Math.floor(Math.sqrt(L)/4),M=4*k+2;
const e=M+1,ℓ=t-L+1,W=M+1;
let A=new Uint8Array(W),B=new Uint8Array(W);A[0]=B[0]=1;
const a=Array.from({length:W},()=>new Uint8Array(2*L)),b=Array.from({length:W},()=>new Uint8Array(2*L));
for(let s=0;s<=t;s++)for(let j=W-1;j>=0;j--){
  const d=s>=ℓ?L+s-ℓ:s>=e&&s<e+L?s-e:-1;
  if(d>=0){a[j][d]=A[j];b[j][d]=B[j]}
  if(j){A[j]=(A[j-2]||0)^((A[j-1]||0)|A[j]);B[j]^=(B[j-1]||0)|(B[j-2]||0)}
}
function right(off,bit){const used=new Set(),ys=[];for(let j=1;j<=k;j++){
  let x=off;while(x<off+L&&(used.has(x)||b[j][x]!==bit))x++;
  if(x===off+L)throw Error("right");used.add(x);ys.push(x);
}return ys}
function left(off,bit,start){const used=new Set(),ys=[];for(let j=start;j<start+k;j++){
  let v=null;
  for(let z=2*j+1;z<=2*j+2;z++){const c=[];for(let x=off;x<off+L;x++)if(a[z][x]===bit&&!used.has(x))c.push(x);
    if(!v||v.c.length<c.length)v={z,c};}
  if(!v.c.length)throw Error("left");used.add(v.c[0]);ys.push([v.z,v.c[0]]);
}return ys}
const r1=right(0,1),r0=right(L,0),l1=left(0,1,1),l0=left(L,0,k+1);
for(let j=0;j<k;j++){
 if(!(b[j+1][r1[j]]===1&&b[j+1][r0[j]]===0&&l1[j][0]<l0[j][0]&&a[l1[j][0]][l1[j][1]]===1&&a[l0[j][0]][l0[j][1]]===0))throw Error("arc");
}
let N=t-M-2*L;
let NR=N-(N%2),NL=N-((N-k)%2);
return {t,k,L,M,NR,NL,log2H:(NR+NL-2*k)*Math.log2(k)+2*k};
~~~
