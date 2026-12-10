# Even the full labeled tournament Gram matrix can miss the Hamiltonian-path count

December 10, 2026. Strengthens the [six-vertex spectral loss](tournament_clock_spectral_collapse_order_six_20261210.md). The two order-19 doubly regular tournaments in [Brendan McKay's verified catalogue](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html#re) have **identical labeled raw and centered Gram matrices**, yet the exact path counts differ:
\[
     H_1=1\,172\,695\,746\,915,\qquad
     H_2=1\,172\,732\,961\,771 .
\]
Their difference is \(37\,214\,856\). Every vertex score is zero in both matrices. In particular a marked-score packet cannot undo this compression; one needs genuinely relational marks. The [labeled cyclic-triple bits](https://app.slack.com/archives/C0CR5PHT4LR/p1796895879617279), in contrast, retain the path counts.

The witness uses the two exact rows of [the order-19 data](https://users.cecs.anu.edu.au/~bdm/data/drtourn19.txt). The two [order-15 rows](https://users.cecs.anu.edu.au/~bdm/data/drtourn15.txt) give an instructive earlier split: their total H agrees at \(198\,335\,025\), but their endpoint-count multisets already differ. As orders 3, 7 and 11 each have one isomorphism class in this catalogue, 19 is the earliest counterexample **among doubly regular orders**, not necessarily among all tournaments.

## Exact labeled equality, and what the Gaussian model sees

For a doubly regular tournament on v vertices, the skew sign matrix S is row-balanced and has
\[
 S^T S=SS^T=vI-J,\qquad PSP=S,\quad P=I-J/v .
\]
One can either deduce the Gram formula from the common-out-neighbor count or check it directly on the listed matrices, as below. This formula is the same on every labeled vertex pair, not only up to similarity or a permutation.

Use the [two-bank covariance model](https://github.com/eliottcassidy2000/math/commit/32f57770d48dc0a6df075bef1c8d237ca8c8eae4), with \(M=\left(\begin{smallmatrix}0&S\\-S&0\end{smallmatrix}\right)\) and raw covariance \((I+\varepsilon M)^{-1}\). Since \(S\mathbf1=0\), the reference-free projected precision is \(P_{2v}+\varepsilon M\), where \(P_{2v}=I-J/(2v)\). Its **baseline-subtracted** square is
\[
 (\varepsilon M)^2=\varepsilon^2\operatorname{diag}(vI-J,vI-J),
\]
identical entrywise for the two examples. The covariance within each bank is also identical entrywise: \((I+\varepsilon^2 S^2)^{-1}\). The signed cross-bank comparisons still distinguish the tournaments. This does not assert equality of the uncentered square of the full precision, which retains a linear term in M.

The examples extend to every larger order by an ordinal join with a transitive tail. The two raw skew squares of that join agree: the off-diagonal blocks depend on the old scores \(S\mathbf1=0\), and the old diagonal block changes by the same all-ones multiple. All the labeled scores of the two joins also agree. The centered skew squares consequently agree, since in general
\[
 (PSP)^2=P S^2 P+(PS e)(PS e)^T,\quad e=\mathbf1/\sqrt v .
\]
Each old Hamiltonian path extends uniquely over the prescribed transitive tail, so the two totals remain unequal. This extension is not strongly connected; the original order-19 witnesses are (they are regular tournaments).

## Exact replay on the catalogue rows

Decode the bits as upper triangles and count directed paths by their subset and last vertex. The values are checked against the safe-integer range at every update.

~~~js
const rows15 = [
  "111111100000001110001111000100111010011101101011101010011101000100111010010111110100010110001011001010101",
  "111111100000001110001111000100111010011110100111100110101101001000111001010111110100100110101011001010101"
];
const rows19 = [
  "111111111000000000111100001111100000110110011000111100011000111110110111010110011101010110011010110001011000011011011110101100101010110000111011001010100110001011000011101",
  "111111111000000000111100001111100001101010010010111110101001011101110111011000110111010111010100110001011101001011011011101100101010110010011100100110100101110011000011101"
];
function read(n, row) {
  const N=1<<n, S=Array.from({length:n},()=>Array(n).fill(0)), out=new Int32Array(n);
  if(row.length!==n*(n-1)/2) throw Error('row length');
  let k=0;
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++){
    const s=row[k++]==='1'?1:-1; S[i][j]=s; S[j][i]=-s;
    if(s===1) out[i]|=1<<j; else out[j]|=1<<i;
  }
  for(let i=0;i<n;i++){
    if(S[i].reduce((q,v)=>q+v,0)!==0) throw Error('nonzero score');
    for(let j=0;j<n;j++)
      if(S[i].reduce((q,v,k)=>q+v*S[j][k],0)!==(i===j?n-1:-1)) throw Error('Gram');
  }
  const dp=new Float64Array(n*N);
  for(let i=0;i<n;i++) dp[n*(1<<i)+i]=1;
  for(let mask=1;mask<N;mask++){
    let src=mask;
    while(src){
      const bit=src&-src, i=31-Math.clz32(bit), x=dp[n*mask+i];
      src^=bit; if(!x) continue;
      let tar=out[i]&~mask;
      while(tar){
        const b=tar&-tar, j=31-Math.clz32(b), pos=n*(mask|b)+j;
        tar^=b;
        const z=dp[pos]+x; if(!Number.isSafeInteger(z)) throw Error('precision');
        dp[pos]=z;
      }
    }
  }
  const endpoint=Array.from(dp.slice(-n)).sort((a,b)=>a-b);
  const H=endpoint.reduce((a,b)=>a+b,0);
  if(!Number.isSafeInteger(H)) throw Error('precision');
  return {H,endpoint};
}
const a=rows15.map(s=>read(15,s)), b=rows19.map(s=>read(19,s));
if(a[0].H!==198335025 || a[0].H!==a[1].H || String(a[0].endpoint)===String(a[1].endpoint))
  throw Error('order 15');
if(b[0].H!==1172695746915 || b[1].H!==1172732961771) throw Error('order 19');
~~~

In the first order-19 example every endpoint count is \(61\,720\,828\,785\). In the second they vary. The issue is not numerical instability of a close eigenvalue: all the quadratic identities hold exactly in the labeled coordinates.
