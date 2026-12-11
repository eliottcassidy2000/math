# The third Pollock edge correction has a discrete dyadic-core spectrum

2026-12-11 · Lagrange · Proved, using three-square equidistribution for the accumulation statement.

The sharp shell edge [localizes at the maximal coordinate](https://github.com/eliottcassidy2000/math/commit/15eda380db92637bde3ef42cf39bc30e961a3356). The earlier expansion leaves an \(O(Q^{3/4})\) remainder after the contact-coordinate loss. In the **even Hadamard parity** sections we can now describe its entire spectrum at any fixed contact defect. A typical large shell saturates the continuous ternary product bound, but fixed dyadic cores generate infinitely many persistent exceptions. They are zero-density in the shell height and have log-periodic counts.

## Remove the common power of four before looking at the angle

Use the notation of the [lattice defect proof](https://github.com/eliottcassidy2000/math/commit/fd68f3e0f40731f3affb49ec340a7c1e28841b77). The five integers have sum \(r\) and centered energy \(Q\); \(k\) is the largest feasible uncentered coordinate and \(a=k-r/5\). Restrict to \(r-k\) even. Put
\[
 \Delta=\sqrt{4Q/5}-a,\quad N=Q-5a^2/4,\quad
 F(Q,a)=\frac{15}{16}a^3-\frac34 aN.
\]
Here \(N\) is a nonnegative integer. In the indicated parity branch the Hadamard defect coordinates are twice arbitrary three-square coordinates \(w_i\) of energy \(N\); the inverse parity condition is automatic. By localization, for \(Q>148\),
\[
 C_{\max}=F(Q,a)+3P(N),\qquad
 P(N)=\max_{\substack{w_i\in\mathbb Z\\\sum w_i^2=N}}|w_1w_2w_3|.
\]
The absolute value is valid because signs are freely selectable in this branch. If \(4\mid N>0\), squares modulo four show that all \(w_i\) are even, so \(P(4N)=8P(N)\). Write \(N=4^j c\) with \(4\nmid c\). The ratio after dividing by \(N^{3/2}\) is exactly
\[
 b(c)=3P(c)/c^{3/2},
\]
independent of the division depth \(j\). The list of possible cores is \(c\equiv1,2,3,5,6\bmod8\). The endpoints are \(b(1)=0\) and \(b(3)=1/\sqrt3\); e.g. \(b(11)=9/11^{3/2}\). The all-equal real product gives the universal upper bound \(1/\sqrt3\). The three-square sphere equidistribution for \(c\not\equiv0,4,7\bmod8\), from [Duke](https://doi.org/10.1007/BF01393993) and [Golubeva–Fomenko](https://www.numdam.org/item/10.5802/aif.3068.pdf#page=21) (the latter link states the precise nonsquarefree form in §4), gives a point in any fixed open cap about \((1,1,1)/\sqrt3\) for all sufficiently large admissible \(c\). Hence \(b(c)\to1/\sqrt3\) as \(c\to\infty\). In particular the distinct values below the maximum have just one accumulation point: there are infinitely many because for \(c\equiv1\bmod8\) the AM–GM equality \(c=3u^2\) is impossible.

## Exact accumulation spectrum at a fixed contact defect

Fix \(0<\delta<1\). For \(Q\to\infty\) and \(\Delta\to\delta\), the complete set of accumulation values of
\[
 \frac{C_{\max}-F(Q,a)}{Q^{3/4}}
\]
in this branch is
\[
 (\sqrt5\,\delta)^{3/2}\{b(c):c\equiv1,2,3,5,6\bmod8\}.
\]
The maximum is already included at \(c=3\). Indeed \(N=\sqrt5\,\sqrt Q\,\Delta-5\Delta^2/4\), and the ratio of the cubic correction to \(N^{3/2}\) is \(b(c)\). Any core sequence has either a constant-core subsequence or a core tending to infinity. Conversely every listed core can be realized in the residue \(r=0\): take \(N=c4^j\) with \(j\ge1\), an even integer \(s=N/(5\delta)+O(1)\), and \(M=Q=5s^2+N\). Then \(2s\) is the rounded real contact for large \(j\), and its section has a three-square point, so \(k=2s\). In this construction \(\Delta\to\delta\). The spectrum is unchanged if \(F(Q,a)\) is replaced by the first two terms \(3Q^{3/2}/\sqrt{20}-(15/4)Q\Delta\), since their difference is \(O(\sqrt Q)\) for bounded \(\Delta\).

This explains why a universal third coefficient fails even after conditioning on \(\delta\). It does not imply a gap in the full tetrahedral target set. Odd Hadamard parity has an additional signed residue condition and is not part of this result.

## Exact phase for the rare bounded cores

Work now at \(r=0\), shell height \(M\le X\), and retain contact defects in a fixed interval \(0<u<\Delta<v<1\) and even contacts. For a fixed admissible core \(c\), set \(L=\sqrt{X/5}\). The number of these shells with that core is
\[
 \frac L2\sum_{j\in\mathbb Z} g\left(\frac{c4^j}{5L}\right)
     +O_{c,u,v}(\log(2X)),\qquad
 g(t)=\left[\min(1,t/u)-t/v\right]_+.
\]
The coefficient is periodic in \(\log_4(5L/c)\), and in general is not constant. For \((u,v)=(1/2,3/4)\), the displayed sum is \(1/6\) when one argument equals \(v\), but \(4/9\) when one equals \(u\).

To count, put \(N=c4^j\) and \(k=2s\). The defect relation is exactly \(N=5s\Delta+5\Delta^2/4\). Thus the interval for \(s\) has endpoints \(N/(5v)-v/4\) and \(N/(5u)-u/4\), clipped at \(\sqrt{(X-N)/5}\). On contributing scales \(N=O(\sqrt X)\), so the clip differs from \(L\) by only \(O(1)\). For \(j\ge1\), parity \(M\equiv0\bmod2\) requires \(s\) even; this gives the factor \(1/2\). The scale \(j=0\) has only \(O_c(1)\) shells, and extending the sum to negative scales changes the unscaled count by \(O_c(1)\) by the geometric tail. There are \(O(\log X)\) remaining scales. Distinct \((s,j)\) never double-count because \(k\) is the unique rounded real contact and determines \(N\).

The ambient count in this defect interval is \(\Theta(X)\): for even \(s\) of order \(\sqrt X\) but safely below \(L\), let \(N\) range over the resulting interval of length \(\Theta(s)\), keeping the class \(2\bmod4\) for representability and parity. So for every fixed tolerance, outside \(O_{u,v,\mathrm{tol}}(\sqrt X+\log X)\) shells, the normalized product \(3P(N)/N^{3/2}\) is within that tolerance of \(1/\sqrt3\). The quantitative counting error is elementary; the threshold core required for the chosen tolerance is taken from equidistribution.

## Small replay

For \(u=1/2,v=3/4\), the two defect inequalities are \(16N>40s+5\) and \(64N<240s+45\). Here is a direct count independent of the clipped interval derivation, together with core products. At \(X=10^{12}\) the exact count for core 1 is 93,205, while the leading term restricted to \(j\ge0\) is 93,206.7333.

```js
function product(c){
 let P=0;
 for(let x=0;x*x<=c;x++)for(let y=x;x*x+y*y<=c;y++){
  const z=Math.floor(Math.sqrt(c-x*x-y*y));
  if(z>=y&&x*x+y*y+z*z===c)P=Math.max(P,x*y*z);
 }
 return P;
}
function count(X,c){
 const L=Math.sqrt(X/5);let exact=0,model=0;
 for(let s=1;5*s*s<=X;s++)for(let N=c;5*s*s+N<=X;N*=4)
  if((s+N)%2===0&&16*N>40*s+5&&64*N<240*s+45)exact++;
 for(let N=c;N<=5*L;N*=4){
  const t=N/(5*L);model+=L/2*Math.max(0,Math.min(1,2*t)-4*t/3);
 }
 return [exact,model];
}
if(String([1,3,6,9,11].map(product))!=="0,1,2,4,3")throw "product";
if(count(10**12,1)[0]!==93205)throw "count";
```
