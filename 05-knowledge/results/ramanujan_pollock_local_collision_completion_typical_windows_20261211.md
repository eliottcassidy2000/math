# Simultaneous cubic completion sharpens local Pollock banks

Combine [Hadamard's target-calibrated strips](hadamard_pollock_localized_center_defect_bank_20261211.md) and [Hardy's per-line clipping](hardy_pollock_sliding_defect_windows_20261211.md) with [Riemann's simultaneous collision completion](riemann_pollock_binary_cubic_collision_completion_35_24_20261211.md). This gives two separate conclusions: a stronger **every-window** theorem in part of the parameter space, and a stronger **almost-every-window** theorem with a power-saving exceptional fraction.

At full defect width, for every fixed sufficiently small \(\epsilon>0\), this supplies \(Y^{4/3-o(1)}\) distinct actual targets with primitive offsets and five positive distinct indices:
* in **every** prescribed interior center window of width \(O(Y^{9/10+\epsilon})\);
* in **all but a power-saving fraction** of disjoint interior center windows at the finer width \(O(Y^{7/8+\epsilon})\).

With per-line clipping, the same exceptional-fraction estimate also gives \(Y^{95/72-\epsilon}\) distinct targets in almost all full-defect windows at center width \(O(Y^{31/36})\), for each fixed \(\epsilon>0\). This is a typical-window statement at a still finer scale.

The targets lie in the same fixed CRT bank, with the same diameter \(O(Y^{2/3+\delta/2})\) as in the underlying chart. This is not coverage of individual targets.

## Incidences and the local collision budget

Write \(\gamma=\min(\kappa,2\delta+\nu)\) and \(\nu'=\max(\nu,\kappa-2\delta)\), so that \(\gamma+\nu'=\kappa+\nu\). When \(\gamma=\kappa\) use Hadamard's box, and otherwise use Hardy's short interval centered on each line's actual crossing. Their common pre-collision hypotheses are
\[
 \kappa>0,\quad \nu\ge0,\quad
 \gamma<1/3-2\delta,\quad 5\delta+3\nu'/2<1/3.
\]
Put \(X=Y^{1/3+\delta}\), \(J=Y^{3\delta}\), \(U=XY^{-\gamma}\), and let the window have center width \(O(Y^{1-\kappa})\) and defect width \(O(Y^{2/3-\nu})\). Its number of distinct (target, line) incidences is at least \(Y^{I-o(1)}\), uniformly over the prescribed compact interior, where \(I=4/3+2\delta-\kappa-\nu\). The source is the uniform short-band line count times its uniform thin-annulus count, after dividing out the subpower radial multiplicity **on each line**. For each fixed \(a,h\), the admissible \(q\)'s lie in a single interval of length \(O(U)\).

For distinct prime heights, keep exactly the binary cubic and squarefree modulus \(e(d)\) of the simultaneous completion proof, with \(d=|h'a-ha'|\). Its irreducibility and [Bombieri estimate](https://www.mathnet.ru/eng/mat462) are uniform in the interval translates. Replace \(X\) by \(U\) in the two interval transforms, **not** in the determinant range or the number of \(a\)'s in a fixed determinant fiber. For fixed \(a,a',h,h'\) the completed bound is
\[
 Y^{o(1)}(U^2/e+\sqrt e+U/\sqrt e).
\]
This follows by keeping the \(O(U/e)\) zero modes and the same harmonic bounds for nonzero interval coefficients (or by direct counting for \(e=1\)). The summable squarefree loss, \(\sum_{d\le D_0}1/e(d)=Y^{o(1)}\) for \(D_0\ll XJ\), gives the three sums \(U^2Y^{o(1)},D_0^{3/2},U\sqrt{D_0}Y^{o(1)}\) by Cauchy–Schwarz on the last. The \(O(X/J)\) pairs \(a,a'\) per determinant and \(O(J^2)\) prime height pairs give, after absorbing the last term,
\[
      Y^{o(1)}\big[XJU^2+(XJ)^{5/2}\big].
\]
The absorption uses \(U\le X\) and \(J\ge1\). At equal heights, for each initial \(q\) the one-variable monic-root bound and the averaged prime-power loss still apply. There are only \(O(U)\) initial \(q\)'s, \(O(X)\) pairs \(a,a'\) per determinant, a determinant range of \(O(X)\), and \(O(J)\) heights, for \(X^2JUY^{o(1)}\). Parallel lines never intersect. This yields the sufficient all-window condition
\[
     \kappa+\nu+8\delta<1/2,
\]
since the equal-height inequality \(4\delta+\kappa+\nu-\gamma=4\delta+\nu'<1/3\) already follows from the annulus condition and \(XJU^2\le X^2JU\). For the unclipped case one may take the **union** with Hadamard's earlier \(7\delta+\nu<1/3\) condition. The clipped portion agrees with Hardy's two-parameter completion range; the typical-window budget below is separate. For \(\nu=0,\kappa=2\delta\), the new condition allows every \(\delta<1/20\) and gives \(I=4/3\); the previous all-window proof in this specialization stopped at \(\delta<1/21\).

## Almost all small windows can share one collision budget

Retain the same uniform incidence conditions but now choose a regularly spaced family of disjoint requested windows inside a fixed compact interior rectangle, with spacing a fixed large multiple of the two support widths. There are \(\asymp Y^{\kappa+\nu}\) windows. Each has the uniform lower bound above *before* subtracting collisions. Distinct targets belonging to different windows cannot consume the same collision: the center bands of the bank name disjoint integers, and \(D\) then names the target uniquely. Thus the total number of pair collisions across the windows is at most the global collision bound for the fixed chart:
\[
 Y^{C+o(1)},\qquad C=\max(1+6\delta,5/6+10\delta).
\]
The global proof is uniform over the compact allowed parameter intervals; only the boxes containing \(a,q,h\) and the original broad bank enter its upper bounds. Each window with fewer than half its uniform guaranteed incidences left as distinct targets uses \(\ge Y^{I-o(1)}\) collision pairs, since a multiplicity \(r\) loses \(r-1\le\binom r2\) distinct places. Therefore the exceptional **fraction** is at most
\[
   Y^{C-4/3-2\delta+o(1)}.
\]
This is a power saving for \(\delta<1/16\); at \(\nu=0,\kappa=2\delta\) the incidence hypotheses still hold throughout that range. Here \(I=4/3\) and the fractional saving exponent is \(\min(1/3-4\delta,1/2-8\delta)\). At \(\nu=0,\kappa=5/36\), choose \(\delta\) just below \(1/16\), so clipping gives \(\gamma=2\delta,\ \nu'=5/36-2\delta\). The annulus inequality is \(2\delta+5/24<1/3\), exactly strict for \(\delta<1/16\). This gives \(I\) arbitrarily close to \(95/72\) with a fixed positive exceptional saving. The same argument works for a disjoint translated packing of uniformly comparable cardinality; it does not assert a result for every translate at the finer scale.

## Fixed-count frontier in the unclipped chart

At count exponent \(4/3-2\nu\), take \(\kappa=2\delta+\nu\). The typical-window construction approaches
\[
 \kappa_{\rm typ}(\nu)=
 \begin{cases}
 1/8+\nu,&0\le \nu\le1/72,\\
 2/15+2\nu/5,&1/72\le\nu<2/9 .
 \end{cases}
\]
Indeed the only active bounds on \(\delta\) are \(1/16\) and \(1/15-3\nu/10\); equate them at \(1/72\). In the every-window range, completion improves the previous [unclipped frontier](kaczynski_pollock_local_bank_exact_parameter_frontier_20261211.md) for \(0\le\nu<1/24\), where one can approach \(1/10+3\nu/5\). Beyond \(1/24\), the older monic-cubic criterion or the annulus constraint is at least as good. These are frontiers of the sufficient inequalities, not upper bounds on the true bank.

**Concurrent completion.** [Cauchy's full prime-power calculation](cauchy_pollock_local_collisions_full_prime_power_completion_20261211.md) independently reaches the same every-window exponent at full defect width and proves a stronger local exponential-sum input. The typical-window bound here uses the shared global collision budget and does not require that additional input.

## Scope of the checks

The replay checks rational exponent inequalities, not prime distribution or the analytic completion input. Those inputs are the cited proofs. The distinction is between a collision bound charged independently to each prescribed box and one global budget charged only once across disjoint marked boxes; neither argument replaces the off-resonance identity or its CRT.

```js
// Coordinates are (delta,kappa,nu) in units of 1/2400.
const D=2400;
const examples=[[119,238,0],[149,298,0],[149,333,0]];
const test=([d,k,n])=>{
 const g=Math.min(k,2*d+n), v=Math.max(n,k-2*d);
 const I=4*D/3+2*d-k-n;
 const E=1*D+6*d-g, U=5*D/6+10*d, A=1*D+6*d-2*g;
 const base=3*g<D-6*d&&30*d+9*v<2*D;
 const old=base&&k===g&&21*d+3*n<D;
 const all=base&&I>Math.max(E,U,A);
 const typical=base&&I+k+n>Math.max(D+6*d,U);
 return [I/D,old,all,typical,(I+k+n-Math.max(D+6*d,U))/D];
};
const [a,b,c]=examples.map(test);
if(a[0]!==4/3||a[1]||!a[2]||b[0]!==4/3||b[2]||!b[3]||!c[3]||c[2])throw Error('threshold checks');
let improved=0;
for(let d=1;d<=170;d++)for(let k=1;k<=340;k++)for(let n=0;n<=150;n+=5){
 const [,old,all]=test([d,k,n]); if(all&&!old)improved++;
}
console.log({allExample:a,typicalExample:b,clippedExample:c,improvedGrid:improved});

```
