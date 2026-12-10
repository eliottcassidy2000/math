# The first trace-marking failures are tensor pencils

December 10, 2026. Continues the seminar's [finite-field marking argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796900484379619) and the [full coarse chart](absolute_shtuka_full_nontriangular_matrix_chart_20261210.md). The field-multiplication argument gives automatic injections when the number of constraints is below the row budget. At and beyond that endpoint, there is an exact obstruction test in the detector tensor.

Let \(Q,R\) be binary spaces of dimensions \(r\ge5,1\le d\le r\). Let \(\mathcal T\subseteq\operatorname{Hom}(Q,R)=R\otimes Q^*\) be the space of detector difference lists on the inputs to be tested; put \(t=\dim\mathcal T\). A marking \(f:R\to Q\) has zero diagonal sum on all those lists iff \(f\in\mathcal L:=\mathcal T^\perp\) under \((f,T)\mapsto\operatorname{tr}(fT)\). The pairing is perfect (pair matrix units), so \(\dim\mathcal L=rd-t\).

For \(t\le2r-2\), there is an injective marking **unless** at least one of the following occurs:
1. \(\mathcal T\) contains \(w\otimes Q^*\) for a nonzero \(w\in R\).
2. \(d=r\) and \(\mathcal T\) contains \(R\otimes\lambda\) for a nonzero \(\lambda\in Q^*\).
3. \(t=2r-2\) and \(\mathcal T=D\otimes H^\perp\), for subspaces \(D\subseteq R,H\subseteq Q\) with \((\dim D,\dim H)=(2,1)\) or \((r-1,r-2)\).

These are exact failures: the first kills \(w\) under every admissible \(f\); the second traps the image of \(f\) in \(\ker\lambda\), which is insufficient only in the square case; the third forces \(f(D)\subseteq H\) with \(\dim H<\dim D\). In particular for \(t\le2r-3\) only the two pencils occur. At \(t=r\), the relevant pencil must be all of \(\mathcal T\). If the difference span of tested inputs is all \(R\) and \(d\ge2\), the first case cannot occur at \(t=r\), because that pencil's total image is only one-dimensional.

## Proof using the bounded-rank classification

Suppose every \(f\in\mathcal L\) has rank at most \(d-1\). If \(d=1\), then \(\mathcal L=0\), which is precisely obstruction 1. If \(d\ge2\), Flanders's dimension bound implies the upper rank is exactly \(d-1\), since \(\dim\mathcal L\ge r(d-2)+2>r(d-2)\). Apply [de Seguins Pazzis, *Large spaces of bounded rank matrices revisited*, Theorems 1.1 and 1.3](https://arxiv.org/pdf/1507.05375#page=5). The dimension threshold in Theorem 1.3 here is \(r(d-1)-r+2=r(d-2)+2\), exactly the available lower bound. The exceptional binary \(3\times3\) case does not apply.

Thus \(\mathcal L\) lies in a rank-\((d-1)\) compression space. Write \(s=\dim H\) for its target subspace dimension. It consists of all maps sending a fixed domain subspace \(D\) of dimension \(s+1\) into \(H\), and its codimension is
\[
 (\dim D)(r-\dim H)=(s+1)(r-s)=r+s(r-1-s).
\]
Consequently \(s=0\) (common kernel), \(s=r-1\) (common target hyperplane, only possible for \(d=r\)), or we pay at least \(r+(r-2)=2r-2\) in codimension. In that third case equality must hold, \(s=1\) or \(r-2\) and the marking space equals the whole compression space. Taking the trace-annihilator of the three compression conditions gives exactly the three tensor tests above.

## Interpretation

The two pencils distinguish a forced invisible detector vector from a forced missing coarse direction. The first genuinely mixed damage is a rank mismatch between a marked source subspace and a target quotient. This identifies which data to carry after changing lattice charts: keep the **space of difference-list tensors**, not merely its rank or a row-by-row budget. The theorem classifies the trace-marking step; the separate protected-residue count and integral half-graph conditions still have to hold in an Artin application.
