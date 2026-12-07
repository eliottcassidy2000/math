# Short-radius cancellation on a positive-angular-fraction cap union

December 7, 2026. This is an upper bound for a genuine growing part of the disk boundary, using the exact [rational-row geometry](RATIONAL-CAPS.md). It is not a pointwise estimate and does not control the unselected arcs.

Fix \(T\) large, \(Q=cT^{1/3}\) for a sufficiently small absolute \(c>0\), and take all oriented primitive normals \(v=(a,b)\) of length \(Q\le q=|v|\le2Q\). At every radius \(R\in[T,T+H]\), \(1\le H\le T\), take the outer half-open cap of thickness \(1/q\) in each such direction. The caps are disjoint and occupy a positive fraction in outer angular projection by the companion geometry. Let \(D(R)\) be the total signed discrepancy (lattice count minus area) on that cap union. Then
\[
 \left|\frac1H\int_T^{T+H}D(R)\,dR\right|
 \ll_c T^{1/3}+\frac{T^{2/3}\log T}{H}+\frac{H}{T^{1/3}}.
\]
For instance \(H=T^{1/3}\) gives \(O(T^{1/3}\log T)\), below the Hardy pointwise scale \(\sqrt T\). The bound is for the signed average, not the average of \(|D|\).

### Proof: a short modular clock is quantitatively separated

In the notation of the companion note, \(m=q^2\), \(k=\lfloor qR\rfloor\), \(\mu^2=-1\bmod m\) and \(\delta=\{qR\}\). Write
\[
 U(R,\delta)=q^{-1}\sqrt{2R\delta/q-\delta^2/q^2}.
\]
The exact row count is the number of integers \(j\) with \(|j+k\mu/m|\le U(R,\delta)\). For \(1\le h\le q/2\), let \(b_h\) be the centered residue of \(h\mu\) mod \(m\). Because \(h^2+b_h^2\) is a positive multiple of \(m\), we have
\[
 \|h\mu/m\|=|b_h|/m\ge\sqrt3/(2q).
\]
Thus any consecutive \(k\)-interval of length \(K\) has geometric exponential sums at these harmonics bounded by \(O(q)\). The Erdős–Turán discrepancy inequality with cutoff \(\lfloor q/2\rfloor\) bounds the error in counting phases \(k\mu/m\bmod1\) in any interval by
\[
 O(K/q+q\log q).
\]
Endpoints are allowed by enclosing them in intervals and shrinking. For a fixed radius parameter \(U_0=O_c(1)\), the periodic row-count function \(z\mapsto\#\{j:|j+z|\le U_0\}\) is a sum of \(O_c(1)\) interval indicators on the circle and has mean \(2U_0\). The same discrepancy bound therefore applies to that function.

### Average at fixed radial phase first

Change variables \(R=(k+\delta)/q\). For each fixed \(0\le\delta<1\) the \(k\)'s form a consecutive interval of length \(qH+O(1)\). Freeze \(U(R,\delta)\) at \(U(T,\delta)\); uniform upper and lower versions of the count use that value plus or minus \(O(H/(\sqrt T q^{3/2}))\), with the lower comparison truncated at zero (or interpreted as an empty interval securely below zero). By the interval discrepancy estimate, the signed integral divided by \(H\), for this one cap, differs from \(\int_0^1 2U(T,\delta)\,d\delta\) by
\[
 O_c\left(q^{-1}+\frac{\log q}{H}+\frac{H}{\sqrt T q^{3/2}}\right).
\]
The \(k\) rounding contributes \(O_c((qH)^{-1})\), already covered. The small-width case where the lower interval is empty costs at most the freezing error in its mean. Exact endpoints do not upset the bound.

Finally \(\int_0^1 2U(T,\delta)\,d\delta\) is **exactly** the cap area at radius \(T\), by substituting \(s=\delta/q\) in the area integral. The cap area at \(R\) differs from it by \(O(H/(\sqrt T q^{3/2}))\). Summing over \(O(Q^2)\) disjoint caps gives \(O_c(Q+Q^2\log Q/H+H\sqrt Q/\sqrt T)\), the displayed result at \(Q=cT^{1/3}\).

### The remaining obstacle

No joint independence of radial phases was used: in each cap, one conditions on the exact phase and then averages the separately marked endpoints. The modular root is what makes the finite clock quantitatively spread at the tested harmonics. The concrete gap to a whole-disk proof is twofold: cover or bound the complementary boundary pieces, and recover pointwise enough local cancellation (a monotone full disk needs windows near radius length \(T^{-1/2}\) to avoid paying more than \(\sqrt T\) in area). The actual signed cancellation on these longer windows does not imply either step.
