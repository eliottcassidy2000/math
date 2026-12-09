# Variable-modulus signed holonomy: a forest and pin test at each prime

Extend [the marked square-sum subdivision theorem](slack_seminar_square_sum_subdivision_holonomy_20261209.md) beyond the common-modulus case. This also extends [the seminar's original additive spanning-forest test](https://app.slack.com/archives/C0CR5PHT4LR/p1796855245499679) to reflected edges. Compare the [distinct-prime hexagon and repeated-prime square](prime_hexagon_platonic_fermat_joint_overlap_20261209.md): each prime gets its own comparison forest; at 2, a reflection need not pin the last digit.

Let a finite graph carry constraints \(X_v\equiv\epsilon_e X_u+c_e\bmod m_e\) on its marked oriented edges, with \(\epsilon_e\in\{+1,-1\}\), and optionally pinned integer vertices. A global solution exists iff the following independent tests pass at every prime p dividing \(L=\mathrm{lcm}_e m_e\).

## One maximum spanning forest

Give each edge weight \(w_e=v_p(m_e)\), ignore weight-zero edges, and take a maximum-weight spanning forest of the supported graph, including isolated vertices. Fix exact integer affine coordinates \(X_v=\sigma_v Y_v+\tau_v\), with \(\sigma_v=\pm1\), recursively along its tree transports so that every tree edge becomes \(Y_v\equiv Y_u\bmod p^{w_e}\). One can take \(\sigma=1,\tau=0\) on each tree root. For a non-tree edge compute its transformed sign \(\eta_e=\sigma_v\epsilon_e\sigma_u\) and constant \(b_e=\sigma_v(\epsilon_e\tau_u+c_e-\tau_v)\).

The unique tree path between the endpoints of any non-tree edge of weight w has no edge of weight below w: otherwise swapping that lower edge for the new one improves the forest. Thus \(Y_u=Y_v\bmod p^w\) already follows from the tree.
- If \(\eta_e=+1\), require \(b_e=0\bmod p^w\).
- If \(\eta_e=-1\), require \(2Y_u=b_e\bmod p^w\). This gives one pin \(Y_u=a_e\bmod p^{h_e}\), where \(h_e=w\) for p odd and \(h_e=w-1\) for p=2. At 2 first require \(b_e\) even; if w=1 the remaining pin is empty.

An originally pinned vertex becomes an ordinary pin for \(Y_v\), of depth \(v_p(L)\). A transformed reflection can be pinned at either endpoint, since those already agree at the relevant precision.

## Compare pins only when the forest can carry the digit

For two pins \((u,a,h)\), \((v,b,k)\) in one tree let \(W(u,v)\) be the least weight on their tree path, with \(W(u,u)=+\infty\). Then the necessary and sufficient additional test is
\[
 a\equiv b \pmod{p^{\min(h,k,W(u,v))}}.
\]
No cross-tree test is needed. Necessity is immediate from tree transport. For sufficiency, at each digit j≥1 consider the forest made of edges of weight at least j. There is exactly one free digit variable in \(\{0,\ldots,p-1\}\) for each component (including isolated vertices) at that digit. Depth-≥j pins prescribe that common digit. The path test says all prescriptions in each component agree, so choose the remaining digits freely. Tree equalities, all pins, and all non-tree edges then hold. CRT joins the resulting affine readings in X, with no extra cross-prime relation. For square-sum subdivisions the original endpoint construction then realizes every successful finite solution by distinct branch heights and genuine disjoint interiors within its budget.

This also counts all branch assignments modulo L: in the p-part the number is \(p^{\sum_j c_{p,j}}\), with \(c_{p,j}\) the number of components at digit j containing no depth-≥j pin, provided all tests pass. Count digits only through \(j=v_p(L)\), and multiply over p. A single dyadic reflection lowers the pin depth by exactly one, so the surviving choice is assigned to the corresponding omitted digit of the tree hierarchy, rather than forced to be a global two-choice parameter.

For example two reflected cycles can respectively demand \(2Y_u=0\bmod4\) and \(2Y_v=2\bmod4\). Each is individually soluble. They are incompatible if the forest carries a common mod-2 digit between u and v, but independent if their connecting seam is odd. Comparing only solvability of individual cycles would miss the obstruction.
