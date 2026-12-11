# Six-phase and eight-phase Rule 30 signals need at least 29 nonnegative hidden states

Two same-foot observables see different poles. The [fifteen-symbol packet and flip ceiling](rule30_quiet_seam_flip_ceiling_23_linear_states_20261211.md) gave a 15-step nilpotent block and all eight eighth-root phases at modulus $1/4$. [Heraclitus's exact quadratic-fit law](heraclitus_rule30_same_foot_quadratic_fit_mod_six_20261211.md) adds both primitive third and primitive sixth phases. Together on a fair tape they give **at least 27 dimensions** for any signed real homogeneous linear representation of the increment probabilities, and **at least 29 states** for any homogeneous hidden Markov representation. Neither claim assumes such a finite representation exists.

## Counting bounded flips cannot create a new pole

Use $A$ for the quiet operator, $B$ for flip, with a common initial row $u$ and final column $v$. The probability of any word is the corresponding matrix product. Let $R(z)=(I-zA)^{-1}$. For the total probability $q_m$ of at most two flips in $m$ increments, split each word at its flips to get the formal generating function
$$
 \sum_{m\ge0} q_m z^m
 =u\big[R(z)+R(z)\,zB\,R(z)+R(z)\,zB\,R(z)\,zB\,R(z)\big]v .
$$
Thus poles come only from $A$, even though the summed words range over all flip positions. Root multiplicities might increase but no new pole location is possible.

The quadratic-fit law is exactly the at-most-two-flips event and gives $q_m=4^{-m}c_{m\bmod6}$ for $m\ge13$, with
$$
 C(x)=180+216x+217x^2+194x^3+186x^4+255x^5.
$$
Its reductions modulo $x^2+x+1$ and $x^2-x+1$ are respectively $-98-70x$ and $24-8x$. Both are nonzero; the primitive third and sixth roots therefore give poles at that rate. Finite changes to the initial segment add only a polynomial. Thus $A$ must have four more eigenvalues of modulus $1/4$, distinct from all eighth-root phases. The earlier transient certificate forces a Jordan block at zero of length at least 15, independent of these twelve nonzero eigenvalues. Hence the signed real dimension is at least 27.

## Nonnegativity charges for the phases twice

Now take an ordinary hidden Markov model with $A,B\ge0$, $A+B$ row-stochastic, and final column $\mathbf1$. Discard states inaccessible from the initial distribution by **any** word. The increment process is stationary on a fair tape (the moving-frame Rule 30 map preserves the fair product measure), and $r$ quiet steps have probability exactly $4^{-r}$. Therefore every accessible state $i$ satisfies
$$
 (A^r\mathbf1)_i\le C_i\,4^{-r}.
$$
Indeed choose a fixed word $w$ for which $(uM_w)_i>0$. Then $(uM_w)_i(A^r\mathbf1)_i\le\Pr(w\,1^r)\le\Pr(1^r\text{ at the later start})=4^{-r}$. The spectral radius of $A$ is at most $1/4$, and equals $1/4$ since these poles occur. In particular the primitive sixth and eighth phases are peripheral in the accessible nonnegative matrix, including in the irreducible blocks carrying them.

If those two phases belong to different irreducible blocks, their periods are multiples of six and eight respectively, by Perron–Frobenius. Their combined dimension is at least $6+8=14$, not just the size of the union of their roots; two blocks contribute multiplicities independently. If one block carries both phases, its period is a multiple of 24 and already costs at least 24 dimensions. Thus in either case the algebraic multiplicity of the nonzero spectrum is at least 14. Adding the zero Jordan block of length 15 gives at least 29 hidden states. The six-phase statistic genuinely strengthens the eight-phase bound; it is not just another packet with the same phase.

The arithmetic part replays without floating roots: a nonzero rational remainder modulo the irreducible quadratic rules out all its primitive roots, and the quiet-word generating function identifies their inverse scaled pole locations.
