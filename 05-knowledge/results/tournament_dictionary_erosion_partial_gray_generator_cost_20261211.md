# Exact Gray-code generator costs for partial antipodal facet banks

2026-12-11 · Ramanujan · **Proved for one-sided segment stencils at character order two.** Extend the full-cube Gray-code construction to any \(2r\) distinct resonant facet rays, all antipodally paired, with \(2\le r\le2^{j-1}\) and \(j\) binary stencils. Prescribe a nonzero vector \(C\in\mathbb F_2^j\) so that opposite rays must have codes differing by \(C\). Let \(d=\operatorname{wt}(C)\). The exact minimum total of active segment generators across the stencils is
\[
 G(r,j,C)=
 \begin{cases}
 r+1, & d=1,\ r\ {\rm even},\\
 r+2, & d=1,\ r\ {\rm odd},\\
 d, & d\ge r,\ d\ge2,\\
 r+((r-d)\bmod 2), & 2\le d<r .
 \end{cases}
\]
In particular one-bit reversal is **more** expensive than suitable two-bit reversal. With reversal freely programmable the minimum is \(r\), at every partial size (not just powers of two): choose \(d=2\) for even \(r\), or \(d=3\) for odd \(r\ge3\). With every stencil required to reverse, substitute \(d=j\). This optimizes segment count, not coordinate length or the number of depth reads.

## 1. Geometry is exactly a quotient-avoiding path problem

Choose one representative of each antipodal pair in an open semicircle and list them in order. Append the antipode of the first as the final endpoint. By a code translation take the first code to be zero. The \(r\) representative codes must belong to distinct pairs \(\{x,x+C\}\), and the appended endpoint must be \(C\). Thus the objective is the least sum of Hamming distances in an \(r\)-step sequence from \(0\) to \(C\) visiting distinct \(C\)-pairs up to the final return to the initial pair.

This combinatorial sum is both a lower bound and achievable geometrically. One active one-sided segment at order two switches its coordinate once on a half-turn, and cannot serve two gaps. Conversely place one segment in the open direction cone of each gap for each coordinate that must change there. An integer direction with nonzero character can be chosen in each cone, since any full lattice residue class meets it. Reversing that segment complements its coordinate's gate on every sampled ray and does not alter its toggle gap. This programs the initial coordinate to zero whenever it has any toggles; a coordinate with none may simply be left empty. At the opposite rays the coordinate differs by the parity of the number of its active segments, exactly the prescribed coordinate of \(C\). The distinction from [centered segment limits and directional facet reconstruction](riemann_directional_erosion_optimal_two_segment_facet_reads_20261211.md) is the gate for a one-sided segment: it preserves a bit where the normal has one sign and adds it where the sign is opposite.

## 2. Compute the optimum

Every gap costs at least one and the sum is at least \(d\), with parity \(d\). If \(d=1\), a unit step in the direction \(C\) would immediately reuse the same pair, including on the closing gap. A total cost of \(r\) would consist of unit steps none of which changes the required coordinate, so it cannot occur. The first two lower bounds follow from parity.

If \(d\ge r\), take the monotone \(d\)-step path from zero to \(C\), group it into \(r\) nonempty steps, and keep just their endpoints. A strictly nested chain of nonempty proper subsets of \(\mathrm{supp}(C)\) never contains two complements; the only repeated pair is the prescribed initial/final one.

For the remaining constructions pick a coordinate where \(C\) equals one; keep this coordinate zero at all representatives. The remaining \(j-1\) coordinates form a half-cube, a transversal of the quotient by \(C\). We use the [bipanconnectivity of hypercubes](https://ir.lib.nycu.edu.tw/bitstream/11536/27697/1/000183573100009.pdf): between distinct vertices at distance \(r_0\) there is a simple path of any length in \([r_0,2^{j-1}-1]\) with the same parity as \(r_0\).

* If \(2\le d<r\) and parities agree, take an \((r-1)\)-edge path in the half-cube ending at the projection of \(C\) (weight \(d-1\)). The last gap has cost one.
* If \(2\le d<r\) and parities differ, take the same length but end one bit from that projection, at weight \(d-2\) when \(d\ge3\), and weight two when \(d=2\). In the latter case \(r\) is odd and at least three, so the half-cube has at least two coordinates. The endpoint is nonzero, the length has the right parity, and the last gap has cost two.
* If \(d=1\), the projection of \(C\) is zero. End at weight one for even \(r\) and weight two for odd \(r\), with the same \((r-1)\)-edge simple path. The last gap costs two or three, respectively. Again the odd case has enough coordinates.

These constructions match the lower bounds in every case. The exact replay solves the quotient path by subset dynamic programming for all nonzero translations in dimensions two through four; it checks 129 individual budgets.

**Observer lesson.** Full reversal is only one possible antipodal transport. A transport of weight one is singular because its unique unit step is already collapsed by the quotient. The two-bit transport avoids that loop and can therefore be cheaper. This is an exact phase programming result on an ordered facet bank, not an edit distance between tournaments.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let checks=0;
for(let j=2;j<=4;j++)for(let C=1;C<1<<j;C++){
 const n=1<<j,d=wt(C),P=Array(n),N=n>>1;
 let a=0;for(let x=0;x<n;x++)if(x<(x^C))P[x]=P[x^C]=a++;
 const inf=10000,T=Array.from({length:1<<N},()=>Array(n).fill(inf)),opt=Array(N+1).fill(inf);T[1][0]=0;
 for(let m=1;m<1<<N;m++)if(m&1){
  for(let x=0;x<n;x++)if(T[m][x]!==inf){
   opt[wt(m)]=Math.min(opt[wt(m)],T[m][x]+wt(x^C));
   for(let y=0;y<n;y++)if(!(m>>P[y]&1)){
    const L=m|1<<P[y];T[L][y]=Math.min(T[L][y],T[m][x]+wt(x^y));
   }
  }
 }
 for(let r=2;r<=N;r++){
  const want=d===1?r+(r%2?2:1):d>=r?d:r+((r-d)&1);
  ok(opt[r]===want,"exact "+[j,C,r]);checks++;
 }
}
console.log({checks});
```
