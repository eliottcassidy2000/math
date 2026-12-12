# A rooted degree–triangle moment separates the heterogeneous Laplacian twins

Consider [Hadamard's cospectral heterogeneous triangle substitutions](https://github.com/eliottcassidy2000/math/commit/450f86f4eb8e554b7a70b0a889eb7c9ff988f7e7). The children of sizes \(a,b,c\) are \(K\to\mathrm{Tr}_{m-|K|}\), with the same fixed tournament \(K\). Reverse only the outer triangle. These boards tie on the outgoing Laplacian polynomial, outdegree multiset, and spanning ordered path-cover counts.

For a vertex \(v\), let \(d_v\) be outdegree and \(\tau_v\) its number of directed triangles. Put \(M_j=\sum_v d_v^j\tau_v\), \(P=abc\), and let \(\tau(K)\) be the total directed triangles in \(K\). Orient the first seam \(a\to b\to c\to a\). Then \(M_0,M_1,M_2\) agree on the two boards, but
\[
 M_3^{+}-M_3^{-}=
       \left(\frac{P}{2}+6\tau(K)\right)(a-b)(b-c)(c-a).
\]
In particular one unlabelled rooted moment separates every pair with three distinct sizes. With \(K=C_3\) and sizes \(3,4,5\), the values are 35730 and 35658, a gap of 72.

## Separate the three rooted contributions

Write \(m\) for the current child size, and \(o\) for its outgoing neighboring size, which changes with the seam. Every vertex of this child participates in \(P/m\) quotient triangles, independently of orientation. Its other triangles are internal to \(K\). Their contribution to \(M_j\) depends only on the shift \(o+m-|K|\), because all vertices of \(K\) point to the same tail. The shifts are the same multiset of pair sums minus \(|K|\), so the internal triangle contribution cancels in the comparison at every \(j\).

For quotient triangles, first replace each child by a transitive tournament. Its contribution is
\[
      \frac{P}{m}\sum_{u=0}^{m-1}(o+u)^j.
\]
Cyclic differences at \(j=0,1,2\) vanish since all actual terms are symmetric in the three sizes, after summing (or use that \(\sum mo\) is the sum of the three unordered pair products). At \(j=3\), after dividing by \(P\), the only nonsymmetric contributions are \(\frac32\sum mo^2+\sum m^2o\); their cyclic differences are respectively \(\frac32 V\) and \(-V\), for \(V=(a-b)(b-c)(c-a)\). This follows by expanding the Vandermonde determinant. Hence the transitive baseline gives \(PV/2\).

Restore \(K\) by replacing its local score packet \(0,\ldots,|K|-1\) by the scores of \(K\). The zeroth and first local moments do not change; the second local moment changes by \(E_2=-2\tau(K)\). Indeed \(\sum_v\binom{d_v}{2}\) counts transitive triples once, so loses precisely \(\tau(K)\) from the transitive baseline. For \(j\le2\), the correction is constant in the shift and the comparison still vanishes. For \(j=3\), the packet correction has the form \(E_3+3E_2(o+m-|K|)\). After weighting by \(P/m\), its cyclic difference is \(-3E_2V\), because \(P\) times the cyclic difference of \(\sum o/m\) is \(-V\). The stated coefficient follows.

This uses only the **joint**, same-vertex reading. For a loopless tournament outgoing Laplacian \(L\), its diagonal satisfies \((L^3)_{vv}=d_v^3-\tau_v\), as there are no directed 2-cycles. The moment is therefore obtainable from the rooted diagonal third powers plus the degrees. The unrooted spectrum cannot pair this local return count back to the corresponding degree. This is a tournament reconstruction result, not a statement about the Hamilton metagraph.

~~~js

function stats(sizes,K,rev){
 let V=sizes.flatMap((m,i)=>Array.from({length:m},(_,j)=>[i,j])),n=V.length;
 const A=V.map(([i,x])=>V.map(([j,y])=>i!==j?Number((j-i+3)%3===(rev?2:1)):x<K.length&&y<K.length?K[x][y]:Number(x<y)));
 const d=A.map(r=>r.reduce((s,x)=>s+x,0)),t=A.map((r,i)=>r.reduce((v,x,j)=>v+x*A[j].reduce((s,y,k)=>s+y*A[k][i],0),0));
 return [0,1,2,3].map(k=>d.reduce((s,x,i)=>s+x**k*t[i],0));
}

const x=[false,true].map(b=>stats([3,4,5],[[0,1,0],[0,0,1],[1,0,0]],b));
if(JSON.stringify(x)!=='[[189,1044,6006,35730],[189,1044,6006,35658]]')throw Error(JSON.stringify(x));
~~~
