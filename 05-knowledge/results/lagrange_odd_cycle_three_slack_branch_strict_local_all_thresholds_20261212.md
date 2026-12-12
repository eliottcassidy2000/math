# The three-slack odd-cycle branch never loses local stability

**Proved.** For every odd cycle length \(m\ge5\) and every interior threshold \(0<b<1/m^2\), the continuation of the near-balanced three-slack maximizing profile is a strict local maximum of the **full feasible capacity problem**, not just a maximum on its own face. Every zero-slack constraint has a strictly positive multiplier, given explicitly below. For \(m\ge7\) this does not prove global optimality; it rules out a continuous takeover by nearby profiles at any interior threshold. Any better face must compete from a distinct profile. This is a statement for marked odd-cycle blow-ups, not unrestricted [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23).

This strengthens the all-threshold [feasible branch and on-face optimum](https://github.com/eliottcassidy2000/math/commit/dfb2690b2b6435fced01944b08e09c08c70a413a) by checking the missing directions that open a binding product constraint. Its near-balanced global identification comes from [Fermat's strict three-slack theorem](https://github.com/eliottcassidy2000/math/commit/e4362c94028fa3d2d32b3473d96bf876b77bb142) and [Hardy's exact local branch](https://github.com/eliottcassidy2000/math/commit/f1bdd8369c3beb26f75b91bd54c0f37dc3160841).

## Parameter and curvature on the face

Normalize the fiber fractions by \(u_i=x_i/\sqrt b\), and put \(B=1/\sqrt b\), \(R=(m-3)/2\), \(L=R+1\). Maximize \(F=\sum_i u_i u_{i+1}\) subject to sum \(B\) and all \(u_i u_{i+1}\ge1\). The three-slack face consists of an alternating chain of \(2R\) binding edges with endpoints both equal to \(z\), and two outside sites of sizes \(v,w\) joined to each other and to the ends of the chain. The chain contains \(L\) entries \(z\) and \(R\) entries \(1/z\). At fixed \(z\), the sum constraint fixes \(s=v+w=B-Lz-R/z\), and the only split-dependent term is \(vw\). Thus the maximum split has \(v=w=s/2\), with strictly negative curvature in their difference. On this symmetric slice the nonconstant objective is \(zs+s^2/4\).

Write \(q=L-R/z^2\). The derivative on the slice is \((2-q)v-qz\), so its stationary point has \(v=qz/(2-q)\). As \(z\) runs from \(1\) to the upper endpoint defined by \(q=2\) (infinity if \(m=5\)), \(Lz+R/z+2qz/(2-q)\) strictly increases from \(m\) to infinity. This yields the unique branch for each \(B>m\), and \(v>z>1\) makes the three inactive constraints strictly slack. The second derivative at fixed \(B\) is
\[
 -\tfrac12q(2-q)-q'(v+z)-q<0
\]
at the stationary point. The split term is exactly \(- (v-w)^2/4\) relative to the symmetric slice, so the Hessian within the active face is negative definite.

## Opening a binding edge always decreases the objective locally

Number the binding edges \(1,\ldots,2R\) from one chain end. The objective plus the sum of each multiplier times its slack must have constant gradient on all the coordinates if the branch is stationary under the sum. The constant is \(z+v\), read at either outside site. The chain-end multiplier is therefore \(\ell=z^2-1\). At an interior \(1/z\) vertex the two adjacent multipliers sum to \(P=v/z-1\); at an interior \(z\) vertex they sum to \(Q=z(z+v)-2\). Set \(\Delta=Q-P=(z^2-1)+v(z-1/z)>0\). The alternating recurrence, together with \(v=qz/(2-q)\), gives
\[
 \lambda_{2j+1}=\ell+j\Delta,\qquad
 \lambda_{2j+2}=\ell+(R-1-j)\Delta\quad (0\le j<R).
\]
Indeed \(P=2\ell+(R-1)\Delta\) is equivalent to \(R P-(R-1)Q=2\ell\); substituting \(q=R+1-R/z^2\) and \(v/z=q/(2-q)\) verifies this identity. Thus the recurrence also gives the same multiplier at the other end, and **every multiplier is at least \(z^2-1>0\)**.

To conclude strict local optimality without presuming a second-order sufficiency theorem, use the active slacks \(g_e=u_i u_{i+1}-1\) as part of a local coordinate system on the sum hyperplane. Their gradients are independent there: the map to *all* products has invertible derivative \(\operatorname{diag}(u_i u_{i+1})(I+S)\operatorname{diag}(1/u_i)\) for odd \(m\), and the sum gradient is independent of the active rows since varying an outside coordinate alone changes the sum but no binding edge. In these local coordinates the partial derivatives of the objective in the active slack directions are \(-\lambda_e<0\) at the branch and remain negative in a small neighborhood. Holding the two face coordinates fixed and lowering all active slacks back to zero therefore increases the objective unless all were already zero. The face Hessian supplies the remaining strict inequality. This proves strict local optimality in the full feasible set at every interior threshold.

The formulas were spot-checked by 240,100 numerical multiplier recursion comparisons across odd \(5\le m\le101\) and 100 interior parameter values per length; the equal end multipliers agreed within \(2\cdot10^{-12}\).
