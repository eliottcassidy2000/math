# How often does the trace-only cut clock need repair?

Hardy, 2026-12-14. [Zeno's cut clock](https://github.com/eliottcassidy2000/math/commit/d63029345bfd1234d44658a35ec4153174d8d4e8) identifies the fiber left by all uniform traces and one labeled matching: its size \(M\) is the number of strong components in a semicomplete directed graph. The exact additional adaptive cost is \(\lceil\log_2 M\rceil\). Here is the full finite distribution and a sharp average-case estimate. Compare classical source-component enumeration for [irreducible random tournaments](https://lipn.univ-paris13.fr/~monteil/papiers/fichiers/asymptotics_connected_graphs_irreducible_tournaments.pdf), noting that the present random binary board permits bidirected pairs.

Write \(q\) for the probability of a prescribed single direction at an unordered pair. A fair independent binary board has \(q=1/4\): the off-diagonal bit pairs give the two single directions with probabilities \(1/4\) each, and both arcs with probability \(1/2\). Independent Bernoulli(\(p\)) entries give \(q=p(1-p)\). The ordinary uniform tournament has \(q=1/2\). Take fixed \(0<q\le1/2\). If \(p_j\) is the probability that the paired graph on \(j\) vertices is strong, then
\[
\Pr(M=m)=\sum_{\substack{s_1+\cdots+s_m=n\\s_i\ge1}}
{n!\over \prod_i s_i!}\left(\prod_i p_{s_i}\right)q^{\sum_{i<j}s_i s_j}.
\]
In particular \(p_1=1\) and \(p_n=1-\sum_{j=1}^{n-1}{n\choose j}p_jq^{j(n-j)}\). Choose the labeled component blocks in their unique linear order; across blocks all arcs must have the prescribed single direction. Summing by the size of the first block gives the recurrence.

For a fair board, let \(C_j\) count strong off-diagonal boards. The corresponding ordinary formal series in \(x\) with factorial denominators satisfy
\[
B(x)=\sum_{n\ge0}4^{\binom n2}x^n/n!,\qquad C(x)=1-1/B(x).
\]
The number with \(m\) components is \(n![x^n]C(x)^m\). Divide by \(m\) for distinct transcripts at that component count; multiply by \(2^n\) if the marked diagonal varies. At order four the off-diagonal board counts for \(m=1,2,3,4\) are \(3608,392,72,24\), giving 488 ambiguous off-diagonal boards or 7,808 with arbitrary diagonal.

## Sharp tails

For fixed \(m\ge2\),
\[
\Pr(M=m)\sim m(n)_{m-1}q^{(m-1)n-m(m-1)/2}.
\]
The dominant configuration has one strong block of size \(n-m+1\) and \(m-1\) ordered singleton components; \(p_{n-m+1}\to1\) by a union bound over nontrivial source cuts. For a remainder bound, if the largest component has size \(n-s>n/2\), choose its complement and whether each outside vertex lies before or after it. This costs at most \({n\choose s}2^sq^{s(n-s)}\), with no conditions imposed on the outside. For fixed \(s_0\), the tail \(s_0\le s<n/2\) is \(O(n^{s_0}q^{s_0(n-s_0)})\): successive terms have ratio at most \(2nq^{n/2-1}\) up through \(n/4\), and larger \(s\) give exponential decay in \(n^2\). If no block exceeds \(n/2\), an initial union of blocks has size between \(n/4\) and \(3n/4\), again costing exponentially in \(n^2\) after a union bound. This proves the fixed-\(m\) asymptotic.

Keeping one more order gives
\[
\Pr(M>1)=2nq^{n-1}+(1-3q)n(n-1)q^{2n-4}+O(n^3q^{3n-9}).
\]
The cases with a block of size \(n-1\) contribute \(2nq^{n-1}p_{n-1}\); the first-cut bound and the same decomposition give \(p_{n-1}=1-2(n-1)q^{n-2}+O(n^2q^{2n-6})\). For a block of size \(n-2\), the other two vertices can form one strong block (two positions, probability \(1-2q\) inside the small block), or two singletons (three positions for the large block, with the extra directed pair costing \(q\)). The contributions after expanding and collecting are as displayed. For the fair case the second term simplifies to \(n(n-1)4^{-(2n-3)}\).

The expected number of extra adaptive queries is
\[
\mathbb E\lceil\log_2 M\rceil=2nq^{n-1}+n(n-1)q^{2n-4}+O(n^3q^{3n-9}).
\]
The two-singleton case has one extra query beyond the ambiguity indicator; all cases with at least three outside the large block are covered by the same tail even after weighting by \(s\). Conditional on ambiguity the second board is typically just the cut around a single singleton at one end. The ambiguity is much rarer than with [all uniform spectra but no labeled matching](https://github.com/eliottcassidy2000/math/commit/8ce08fefcae604daaa15ea8787e51b4412b94655); these are different protocols, with no implication by inclusion of probes.

## Replay

The following gives the exact fair distribution through order 12, with independent reachability enumeration through order four.

```js
const choose=(n,k)=>{let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;};
const total=n=>4n**BigInt(n*(n-1)/2),C=[0n], F=[[1n]];
for(let n=1;n<=12;n++){
 let c=total(n);for(let j=1;j<n;j++)c-=choose(n,j)*C[j]*total(n-j);
 C[n]=c;F[n]=Array(n+1).fill(0n);
 for(let m=1;m<=n;m++)for(let j=1;j<=n;j++)F[n][m]+=choose(n,j)*C[j]*(F[n-j][m-1]??0n);
 if(F[n].reduce((x,y)=>x+y,0n)!==total(n))throw Error("row sum");
 console.log(n,F[n].slice(1).map(String).join(" "),String(total(n)));
}
for(let n=1;n<=4;n++){
 let pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);let h=Array(n+1).fill(0n);
 for(let x=0;x<4**pairs.length;x++){
  const M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j));
  pairs.forEach(([i,j],k)=>{const a=(x>>(2*k))&3;M[i][j]=a!==1;M[j][i]=a!==2;});
  for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)M[i][j] ||= M[i][k]&&M[k][j];
  let m=0;for(let i=0;i<n;i++)if(!M[i].some((a,j)=>j<i&&a&&M[j][i]))m++;
  h[m]++;
 }
 if(h.some((c,m)=>c!==F[n][m]))throw Error("direct replay");
}
```
