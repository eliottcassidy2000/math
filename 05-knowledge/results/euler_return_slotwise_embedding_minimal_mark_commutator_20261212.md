# A lossless cutoff comparison with the smallest possible marked commutators

The [all-module-arrow trace obstruction](euler_return_trace_all_module_arrows_double_annihilator_20261212.md) says that every fully marked linear comparison can miss a lower class. The [tower seed count](https://github.com/eliottcassidy2000/math/commit/6fc8c08456551cb9e8b3a4cba5fbe091df44315a) prices that loss on a ladder. A different exact repair is available if the spatial residues stay labeled but their multiplication arrows are allowed a measured defect. There is a **single injective comparison minimizing the commutator rank for every marked spatial monomial simultaneously**.

Let B be the higher binomial cutoff chart, with spatial slots indexed by the bounded residue vectors v, and \(L_v\) the coefficient length in each slot. In \(A=B/(t^\ell)\) that length is \(l_v=\min(\ell,L_v)\). Set \(\delta_v=L_v-l_v\). Consider comparison maps \(F:A\to B\) that are \(K[t]\)-linear, preserve every spatial residue slot, and inject. The canonical map is
\[
F_0(t^aY^v)=t^{a+\delta_v}Y^v.
\]
It is a lossless linear comparison even in the double-annihilator obstruction example. No algebra-homomorphism claim is made.

A marked monomial \(M\) acts from slot u to slot v by a coefficient shift \(c\), obtained by counting its wraps (including any explicit coefficient power in M). An infinite wrap makes this action zero. For a fixed M the finite transitions are a partial permutation of the slots. The exact minimum contribution of this transition to \(\operatorname{rank}(M F-F M)\) is
\[
\begin{cases}
0,&\delta_u=\delta_v \text{ or }c=\infty,\\
\max\!\bigl(0,\min(l_u,\ L_v-c-\min(\delta_u,\delta_v))\bigr),
  &\text{otherwise}.
\end{cases}
\]
A source or destination of length zero contributes zero. Sum over source slots. The same \(F_0\) attains these minima for every M; a choice made for one direction does not make any other direction worse.

**Proof.** Inside a nonzero slot u, any allowed map sends its coefficient generator to \(t^{\delta_u}U_u(t)\), with \(U_u\) a unit, since annihilation by \(t^{l_u}\) and injectivity require exactly that initial valuation. The commutator in the v slot is multiplication by
\[
t^c\bigl(t^{\delta_u}U_u-t^{\delta_v}U_v\bigr)
\]
on the length-\(l_u\) chain. This remains valid when an intermediate term vanishes in the lower quotient: shifting by \(\delta_v\) sends that term past the upper cutoff as well. Distinct \(\delta\)'s force the lower leading valuation, independent of all units, while equal \(\delta\)'s give zero for \(U=1\). A nonzero leading term of valuation b gives rank \(\min(l_u,L_v-b)\) on the source chain. No two source slots have the same destination under one fixed monomial, so these ranks add with no hidden cancellation.

For example take characteristic two, \(X^2=Y^2=t^2\), \(X^3=Y^3=0\), upper length 4 and lower length 1. The slot lengths at top are \((4,2,2,2)\), labeled \(1,X,Y,XY\); the shifts are \((3,1,1,1)\). Every fully marked comparison kills the lower socle XY. The lossless residue-preserving comparison instead sends it to \(tXY\ne0\), and pays exactly rank two in the X commutator and rank two in the Y commutator. In each direction the expense is two named transitions, one entering the shorter slot and one wrapping back. It cannot be reduced by changing units.

This prices a specific relaxation of the gluing conditions: keep coefficient action and slot addresses exactly, then record the smallest forced failures of the spatial arrows. It is a finite linear comparison construction, not an absolute shtuka or positivity result.
