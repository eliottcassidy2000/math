# The exact two-term frontier entropy at every odd sliding width

2026-12-11. Use the [odd-window report transfer and long-count optimum](https://github.com/eliottcassidy2000/math/commit/87c9522e03cbdf7fb45ba4f779586fa19449bc12) and its [unique maximizing cycle](https://github.com/eliottcassidy2000/math/commit/9bcd611c49ebdcd82c8a18b3c001b9df1e6780a7). Write m=2k+1≥5 and b=m−2=2k−1. If λ(z) is the Perron growth factor for optimum banks weighted by z per omitted report of span m−1, then, at each fixed odd width,

    log λ(z) = (k/b) log z + (1/b) z^(−1/b) + O_m(z^(−2/b)).

Consequently the entropy per shift at omitted-long density k/b−δ has the exact two terms

    s(k/b−δ) = b δ[log(1/δ)+1−2 log b] + O_m(δ²).

The coefficient 1/b comes from counting **all** first-order defect loops, not just showing that one exists. It recovers the width-five constants without using that width's separate generating function.

## Defect is the sum of intermediate gaps

On a closed transfer walk of length L, lift the omitted paths to a periodic gap tape: each site has one outgoing and one incoming omitted edge of length g_i∈{1,…,m−1}, with g_i+g_(i+g_i)≥m. Conversely these conditions, together with exactly k omitted edges inside every width-m window, recover the pairing transfer. The k within-window edges count by double counting: a gap g is seen in m−g windows, so Σg_i=(m−k)L=(k+1)L. The count is over a period with multiplicities and remains valid even if L<m. If R is the marked number of gaps m−1, then

    kL−bR = Σ_i [g_i−1−b·1_(g_i=m−1)].

The summand e(g) is zero at 1 and m−1, and equals g−1 at intermediate gaps. On each strongly connected component the original normalized edge weights and the transfer M(t) weighted by t^e(g), with t=z^(−1/b), have identical cycle products, hence differ by diagonal conjugacy: fix a vertex and use path sums of the weight difference as potentials. Thus λ(z)=z^(k/b) ρ(M(t)). At t=0 the only recurrent component is a simple cycle of length b. Indeed the zero-defect tape uses only short gaps 1 and long gaps b+1, and every vertex receiving exactly one edge implies that the short-start indicator repeats modulo b. Adjacent short starts are impossible since 1+1<m, and the frontier density leaves exactly k−1 shorts in b sites. Hence there is one double-long slot and otherwise alternation, so all such patterns are rotations of one cycle. In particular its eigenvalue 1 is simple, and other eigenvalues of M(0) are zero or nontrivial bth roots of unity.

## The unique one-defect tape at every admissible period

With total defect one, there is exactly one gap 2; pin it at site 0. Every other gap is 1 or b+1. The reward identity forces kL≡1 mod b, so L≡2 mod b. Period L=2 is impossible since the gap 2 would be followed on its own path by another gap 2, violating 4<m. For all larger admissible L, write s_i for the short-start indicator (s_0=0). One incoming edge at each site gives the exact recurrence modulo L

    s_i − s_(i−b) = 1_(i=b) − 1_(i=1).

Here the missing usual long at site 0 is replaced by the gap 2. Because gcd(b,L)=1, this recurrence and s_0=0 determine a unique tape if one exists. Once the tape is determined, the entire pairing state at any position is determined by the within-window edges, so there is also at most one rooted closed transfer walk.

At L=m=b+2 the tape exists explicitly. Site 0 goes ahead by 2. Sites 1 and 2 go ahead by m−1, which is −1 modulo m. The resulting three-cycle on residue classes is 0→2→1→0. On the remaining residue classes put adjacent transpositions 3↔4, 5↔6, …, with actual jumps 1 and m−1. Every two successive gaps sum to at least m. The window at positions 1,…,m has pairs (1,m),(3,4),…,(m−2,m−1), and singleton 2. This is a zero-defect transfer state as well: in the b-periodic frontier tape choose the short starts to be the residues of 3,5,…,m−2 and put longs everywhere else. There are k−1 isolated short residues, and its window 1,…,m has the stated pairing. The one-defect period-m loop can therefore be padded at that state with any number of length-b zero cycles. It follows there is exactly one rooted one-defect tape for L=m+jb, j≥0, and none at other lengths.

## Extract the pressure coefficient and tilt

The coefficient of t in Tr M(t)^L is L times the number of those pinned-defect tapes: the unique marked edge gives L distinct choices of time origin. Hence the derivative at t=0 of the resolvent trace Tr(I−uM(t))^−1 is

    Σ_(j≥0) (m+jb) u^(m+jb) ∼ 1/[b(1−u)²] as u↑1.

The only eigenvalue of M(0) at 1 is simple. Its analytic continuation is 1+c_m t+O_m(t²); the rest of the resolvent trace derivative is analytic near u=1. The singular part is c_m u/(1−u)², so c_m=1/b exactly. For positive small t the continued eigenvalue is the Perron root: the critical component is the only component with a positive eigenvalue approaching one. This proves the pressure expansion.

Equivalently define the entropy at a density by the limit of exponential counts in shrinking density neighborhoods after taking tape length large. Exponential tilting on the leading finite-state component gives the Legendre transform of log λ; the Perron Markov chain attains it at the derivative, and the partition function gives the matching upper bound. Here δ=t/b²+O_m(t²), by differentiating the analytic expansion. Inserting t=b²δ+O_m(δ²) into the transform yields the two terms above.

## Exact one-defect replay

The following independently checks the tape explicitly reconstructed from the recurrence for widths 5 through 41 and the first 16 admissible lengths at each width.

```js
const mod=(x,n)=>(x%n+n)%n;
let count=0;
for(let k=2;k<=20;k++){
 const m=2*k+1,b=m-2;
 for(let j=0;j<=15;j++){
  const L=m+j*b, stop=((k-1)*L+1)/b;
  const g=Array(L).fill(m-1);g[0]=2;
  for(let a=1;a<stop;a++)g[mod(a*b,L)]=1;
  if(new Set(g.map((x,i)=>mod(i+x,L))).size!==L)throw Error("incoming permutation");
  if(g.some((x,i)=>x+g[mod(i+x,L)]<m))throw Error("three appearances");
  const long=g.filter(x=>x===m-1).length;
  if(k*L-b*long!==1)throw Error("defect");
  for(let j=0;j<L;j++){
   let pairs=0;for(let i=0;i<m;i++)pairs+=Number(i+g[(i+j)%L]<m);
   if(pairs!==k)throw Error("wrong window width");
  }
  count++;
 }
}
console.log({count});
```
