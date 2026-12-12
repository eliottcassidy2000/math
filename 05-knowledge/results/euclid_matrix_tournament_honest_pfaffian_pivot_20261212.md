# Matrix–tournament dictionary: when two-vertex elimination stays a tournament

2026-12-12. A [fixed Hamiltonian spine](https://app.slack.com/archives/C0CR5PHT4LR/p1797042152319319) on \(m+1\) vertices leaves \(\binom m2\) chords. A pair of such labeled tilings is an arbitrary \(m\times m\) binary board off the diagonal, one half-board per tiling. This counts labeled tiles with a marked spine, not ordinary metagraph classes. The entry below concerns a different matrix operation on an individual decoded tournament: the skew-adjacency Schur complement at an edge. It is invariant under relabeling, and its legality is even invariant under switching. It is a test of which matrix moves remain tournament moves, not an identification with an absolute shtuka.

Let \(S\) be the skew sign adjacency, and fix an ordered edge \(p\to q\). For a remaining vertex \(i\) put \(a_i=S_{pi}, b_i=S_{qi}\), and \(\epsilon_i=a_i b_i\). Write \(D\) for the skew matrix after simply deleting \(p,q\). Direct two-by-two elimination gives the reduced skew matrix
\[
 D'_{ij}=D_{ij}+b_i a_j-a_i b_j.
\]
The Schur complement is always an integral skew matrix, but it need not have tournament entries.

## A sharp local dictionary

The following conditions are equivalent:

1. \(D'\) is the skew matrix of an ordinary tournament.
2. Every four-set containing \(p,q\) has skew determinant 1 (equivalently its Pfaffian has magnitude 1).
3. Switch to make \(p\) a source. Then \(q\) is a **singleton strongly connected component** of the remaining tournament.
4. For every subset \(I\) avoiding \(p,q\), the principal determinants satisfy \(\det S[I\cup\{p,q\}]=\det S[I]\).

For 1 and 2, the four-vertex Pfaffian in order \(p,q,i,j\) is exactly \(D'_{ij}\). Its possibilities are \(\pm1,\pm3\). For 3, after making \(p\) a source all \(a_i=1\), so the correction becomes \(b_i-b_j\). Where \(b_i=1,b_j=-1\), legality requires \(j\to i\): every inneighbor of \(q\) must beat every outneighbor. Equivalently \(q\) belongs to no directed triangle, which is equivalent to its SCC being a singleton in a tournament. Switching does not change any relevant principal determinant.

Moreover, in the legal case elimination is **exactly cut switching** of the deletion card:
\[
 D'=\operatorname{diag}(\epsilon)\,D\,\operatorname{diag}(\epsilon).
\]
Indeed equal products \(\epsilon_i,\epsilon_j\) give correction zero; unequal products give correction \(\pm2\), whose only legal output flips \(D_{ij}\). Block unitriangular integral congruence splits the original matrix into the pivot block and \(D'\), also after restriction to any \(I\cup\{p,q\}\). Sandwiching \(D'\) by the signs identifies it with \(D\). Thus 2 implies 4, and 4 trivially implies 2 by using pairs \(I\). In fact the integral Smith factors on \(I\cup\{p,q\}\) are those on \(I\) with two additional units. The integer lift keeps its whole principal determinant ledger precisely when its four-point seam tests pass. In the source-normalized gauge, deleting \(q\) also preserves the Hamiltonian-path count, by the singleton-SCC deletion principle. This last count statement is about that gauge, not arbitrary switching of the original tournament.

## A global invariant does not guarantee a local step

For \(m\) remaining vertices and a fixed pair, the exact probability of legality in a uniform tournament is
\[
 2^{-m}\sum_{k=0}^m\binom mk\,2^{-k(m-k)}.
\]
Indeed the \(\epsilon_i\) are independent fair signs; conditional on \(k\) plus signs, all \(k(m-k)\) crossing signs are forced and the rest are free. The sum is \(2+o(1)\): at \(k=1,m-1\) the terms are \(O(m2^{-m})\); for \(2\le k\le m/2\) use \(2^{-k(m-k)}\le 2^{-km/2}\), and bound by the tail of \((1+2^{-m/2})^m\). The union bound shows that an asymptotically vanishing proportion of random tournaments admit even one legal first pair.

Even determinant one does not suffice. On eight vertices labeled \(0,\ldots,7\), take mask **220519990** in lexicographic pair order (bit 1 means reverse the lower-to-higher arc). Its full Pfaffian is \(-1\); every pair lies in at least one four-set with Pfaffian magnitude 3, so every two-vertex step leaves the tournament category. Exact enumeration verifies that no smaller even-order determinant-one counterexample exists; six is the largest necessary full scan (32,768 labeled masks). This separates the global condition from the usual notion of [unimodular tournaments](https://arxiv.org/abs/2109.11809). There is no external novelty claim; the explicit distinction and exact replay are the contribution here.

~~~js
function check(n,mask){
  const E=[],A=Array.from({length:n},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    A[i][j]=(mask>>E.length&1)?-1:1; A[j][i]=-A[i][j]; E.push([i,j]);
  }
  const memo=[1];
  function pf(S){
    if(memo[S]!==undefined)return memo[S];
    const p=S&-S,i=31-Math.clz32(p); let out=0,sign=1;
    for(let K=S^p;K;K&=K-1){
      const q=K&-K,j=31-Math.clz32(q);
      out+=sign*A[i][j]*pf(S^p^q); sign=-sign;
    }
    return memo[S]=out;
  }
  const legal=E.filter(([p,q])=>E.every(([i,j])=>
    i===p||i===q||j===p||j===q||
    Math.abs(pf((1<<p)|(1<<q)|(1<<i)|(1<<j)))===1)).length;
  return [pf((1<<n)-1),legal];
}
for(const n of [2,4,6])for(let m=0;m<2**(n*(n-1)/2);m++){
    const [pf,legal]=check(n,m);
    if(Math.abs(pf)===1&&!legal)throw Error("smaller exception");
}
const got=check(8,220519990);
if(got[0]!==-1||got[1]!==0)throw Error("eight-point witness");
~~~
