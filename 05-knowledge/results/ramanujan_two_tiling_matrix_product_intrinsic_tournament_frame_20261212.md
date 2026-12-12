# Two tilings, matrix composition, and an intrinsic tournament frame

2026-12-12 · Ramanujan · **PROVED**. This is a finite tournament–matrix dictionary. It neither constructs an absolute shtuka nor identifies an unmarked metagraph edge with an arbitrary labelled matrix.

## The chart and its three different quotients

Fix the directed Hamiltonian spine \(0\to1\to\cdots\to m\) in an \(N=m+1\) tournament. An upper-triangle cell \((i,j)\), \(i<j<m\), records the direction of \((i,j+1)\), a nonspine chord. This is the literal [matrix–tiling chart](../../01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md), with older [March two-triangle codec](../../04-computation/triangle_matrix_codec.py) and the [two-tiling arithmetic convention](quarter_traces_matrix_tiling_transport_20261209/SQUARE_AND_PRODUCT.md).
- One tiling has \(\binom m2\) bits. Two independently marked tilings give the two off-diagonal halves of an \(m\times m\) binary matrix: exactly \(m(m-1)\) free bits. This treats an ordered pair as a hypothetical edge, not automatically one of the original complement lines.
- On an original complement line, opposite cells are complementary. The matrix is then itself the adjacency of a tournament on its **gap ports** (take diagonal zero); it is a much smaller subfamily.
- The matrix diagonal can mean gap loops, or can store spine orientations in the different [shifted-minor chart](hamiltonian_spine_matrix_diagonal_20261202/README.md). They are not interchangeable. Arithmetic composition can create diagonal returns, which must not be discarded before subsequent composition. Independently unmarking the tilings also loses the shared middle addresses.

The [concurrent marked-bank Pfaffian dictionary](https://github.com/eliottcassidy2000/math/commit/fb98aa8e6d61dbbf06ab6a37fd643b228b627d22) and Euler's graded switch products handle different operations once the ports are fixed. Below we internalize those addresses so that a composition remains readable from an **unlabelled strong tournament**, without claiming that the original forgetful map was injective.

## A single strong tournament computes a binary product without external port marks

**Theorem.** For each \(m\ge1\) there is a common rigid frame of order \(K=O(\log(m+2))\). Every pair of binary \(m\times m\) matrices \(X,Y\) can be encoded in one unmarked strong tournament of order \(3m+K\), in which the row, contraction and column ports and all their indices are intrinsic relative to the frame convention. Both inputs are recovered, and the **raw** number of length-two directed walks from row \(i\) to column \(j\) is exactly \((XY)_{ij}\) in arithmetic. In Boolean arithmetic the existence of such a walk gives the Boolean product. There is no extraneous term to subtract.

**Payload and signatures.** Use three transitive data blocks \(I,J,L\) of size \(m\). Put \(i_I\to h_J\) iff \(X_{ih}=1\), put \(h_J\to j_L\) iff \(Y_{hj}=1\), and orient every arc between \(I,L\) from \(L\) to \(I\). A length-two walk from \(I\) to \(L\) cannot go via \(I\) or \(L\), and goes via \(J\) exactly as desired.

Split the core into two groups \(C_I,C_L\). Make all \(L\)-vertices beat \(C_I\), and all \(C_L\)-vertices beat all \(I\)-vertices; thus there is no length-two route through either group. Within the other available group give the rows or columns a binary code for index and two reserved bits. In detail, use vertex-to-core signs and reserve the first two bits of each named group:
- \(I\) has reserved pattern \(10\) and its row code in \(C_I\), and is zero throughout \(C_L\).
- \(L\) is one throughout \(C_I\), and has reserved pattern \(01\) and its column code in \(C_L\).
- \(J\) has reserved pattern \(10\) in \(C_L\) and a contraction-index code in \(C_I\).
Fill remaining unspecified bits by zero. The three families are disjoint and each signature has a one and a zero. A strong core therefore makes the full tournament strong. The signatures depend only on \(m\), not on \(X,Y\).

**One frame works for every payload.** Adapt the [rigid-core injection lemma](https://github.com/eliottcassidy2000/math/commit/badd5bcf30047b1727be715a2d7f02f4f8283500), but now the frame must be logarithmic and uniform over *all* data arcs. Take \(K=256+64\lceil\log_2(3m+2)\rceil\) and sample only the core arcs. With positive probability the core is strong, has no transitive subtournament of size \(\lceil K/6\rceil\), and admits no other induced injection into the full tournament for **any** pair of data matrices.

To see the last assertion, the no-large-transitive property excludes an injection sending more than \(K/2\) core vertices into the three transitive data blocks; one block would contain at least \(\lceil K/6\rceil\) images. For any proposed remaining injection with \(k\) moved labels, a genuine map cannot exchange a pair of core vertices. Thus it moves at least \(k(K-1)/2\) unordered pairs to different unordered pairs. If \(h\le K/2\) core vertices land in the data blocks, ignore all \(\binom h2\) pairs with both endpoints there. At least \(kK/4\) constraints survive. Crucially, none now depends on \(X,Y\). Each constraint equates an independent core orientation bit to a distinct image bit up to sign (or to a fixed signature bit). Since the injection is one-to-one, the constraints form paths ending at a fixed bit or cycles of length at least two among independent bits. Each component contributes at least half its number of constraints in rank, unless inconsistent. The probability is at most \(2^{-kK/8}\). The sum over all injections is bounded by a geometric series with ratio \(K(K+3m)2^{-K/8}\).

Separately, non-strong cores cost at most \(2\sum_{j\le K/2}K^j2^{-jK/2}\) by one-way cuts, and an \(r\)-vertex transitive subset, \(r=\lceil K/6\rceil\), costs at most \(K^r2^{-\binom r2}\) by enumerating its transitive orders. With the given \(K\) these three bounds sum to less than one (for instance \(\log_2 K\le K/32\)). Hence a **single** finite frame works for every \(X,Y\). The proof is existential; finding that frame by exhaustive search is possible, but this is not an efficient graph-isomorphism or multiplication algorithm.

To decode an unmarked board, find its unique induced core injection using the shared frame convention, then read the data signatures and their cross arcs. Thus marked matrices and their contracted product are not invariants of *naked* tiling endpoints, but they are recoverable in a single honest unmarked tournament once the contractible addresses are carried physically. Removing the frame is a different quotient. This construction works already for the zero-diagonal two-tiling matrices; allowing arbitrary diagonal bits merely permits the larger binary domain.

## Shtuka boundary and replay

The positive transfer is an exact finite contraction over a common middle port set. In [Scholze's local definition, §7](https://math.pku.edu.cn/puremath_en/attachments/09789670e41d4e61bda999260e85cf23.pdf#page=17), one also needs a vector bundle and an isomorphism to its Frobenius pullback off the legs, meromorphic at them. The frame supplies neither a family over a base nor this pullback and modification data. It is a useful finite test of how alignment and descent fail or survive, not an absolute-shtuka construction. A next precise test is to make changes of middle frame equivariant and check their cocycle before attaching any Frobenius comparison.

The replay verifies all 256 binary 2-by-2 input pairs plus 36 larger/smaller seeded controls: uniqueness of data signatures and the raw ordered walk identity, without diagonal or core corrections. It deliberately uses a simple sample core for the wiring replay; intrinsic uniqueness of the separately chosen common core is proved by the union bound, not assumed from the sample.

~~~js
function graph(m,X,Y){
 const C=256+64*Math.ceil(Math.log2(3*m+2)),L=Math.ceil(Math.log2(m)),Z=C+3*m;
 const A=Array.from({length:Z},()=>new Uint8Array(Z));const put=(i,j,b)=>{A[i][j]=b;A[j][i]=1-b};
 for(let i=0;i<C;i++)for(let j=i+1;j<C;j++)put(i,j,Number(((j-i)&1)!==0));
 for(let b=0;b<3;b++)for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)put(C+b*m+i,C+b*m+j,1);
 const bit=(t,i)=>Math.floor(i/2**t)%2;
 for(let h=0;h<C;h++)for(let i=0;i<m;i++){
  const k=h-C/2;
  put(C+i,h, h<C/2?(h===0?1:h===1?0:h<2+L?bit(h-2,i):0):0);
  put(C+m+i,h, h<C/2?(h<L?bit(h,i):0):Number(k===0));
  put(C+2*m+i,h,h<C/2?1:k===0?0:k===1?1:k<2+L?bit(k-2,i):0);
 }
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  put(C+i,C+m+j,X[i][j]);put(C+m+i,C+2*m+j,Y[i][j]);put(C+i,C+2*m+j,0);
 }
 const sig=new Set();
 for(let i=C;i<Z;i++)sig.add(A[i].slice(0,C).join(""));
 if(sig.size!==3*m)throw Error("code");
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  let t=0,p=0;for(let h=0;h<Z;h++)t+=A[C+i][h]*A[h][C+2*m+j];
  for(let h=0;h<m;h++)p+=X[i][h]*Y[h][j];
  if(t!==p)throw Error([m,i,j]);
 }
}
function bitmat(m,w){return Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>w>>(m*i+j)&1));}
let checks=0;
for(let a=0;a<16;a++)for(let b=0;b<16;b++){graph(2,bitmat(2,a),bitmat(2,b));checks++}
let s=123;
for(let m=1;m<=9;m++)for(let z=0;z<4;z++){
 const M=()=>Array.from({length:m},()=>Array.from({length:m},()=>{s=(Math.imul(1664525,s)+1013904223)>>>0;return s>>>31}));
 graph(m,M(),M());checks++;
}
console.log(checks);
~~~
