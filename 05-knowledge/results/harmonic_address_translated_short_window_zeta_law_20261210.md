# The independent zeta address law survives translated short windows

The [global independent-window result](harmonic_address_finite_window_collision_buchstab_transition_20261210.md) and [averaged fixed-shift CRT law](prime_valuation_shift_averaging_recovers_independent_zeta_law_20261210.md) meet at a third statement: a single translated, substantially sublinear window has the zeta address law at prime-detecting precision, for almost every translation. No Hardy--Littlewood input is used, and the offset tuples need not repeat across windows.

Fix \(k\ge2\) and \(2/15<\theta_0<\theta_1<1\). For \(x\in[X,2X]\cap\mathbb Z\), take \(k\) distinct ordered uniform offsets \(1\le h_i\le H\) in the same window, and ask that \(x+h_i\) all have the same exact valuation prefix at primes up to \(z=\lfloor\sqrt{3X}\rfloor\). Denote the shared integer by \(D\). Outside a set of \(o(X)\) centers \(x\), uniformly for integer \(X^{\theta_0}\le H\le X^{\theta_1}\), the matching probability is
\[
  \frac{\zeta(k)+o(1)}{(\log X)^k},\qquad
  \mathcal L(D\mid\text{match})\longrightarrow
        \bigl(d^{-k}/\zeta(k)\bigr)_{d\ge1}
\]
in total variation. Jointly the rescaled offsets \(h_i/H\) converge to independent uniforms on \([0,1]\), independent of \(D\). The conclusion also holds for independent offsets drawn with replacement, with the same leading constant.

## Exact window bins

For all such windows, endpoints are \(\le3X\). Every integer \(n\) there is either \(z\)-smooth, in which case its address is \(n\), or \(n=dq\) with a unique prime \(q>z\) and a \(z\)-smooth cofactor \(d\). Two primes both \(>z\), counted with multiplicity, would have product \(>3X\). Consequently the size \(B_d(x,H)\) of bin \(d\) is its singleton indicator plus the number of primes
\[
 \max(z,x/d)<q\le (x+H)/d
\]
when \(d\) is smooth. The count of ordered distinct matches is exactly \(\sum_d (B_d)_k\); for independent draws use \(\sum_d B_d^k\).

## All small bins at almost every common center

Use [Guth--Maynard, Corollary 1.4](https://arxiv.org/abs/2405.20552), the almost-all prime number theorem for a specified short length above exponent \(2/15\), with exceptional density bounded by \(\exp(-c(\log X)^{1/4})\) and the same type of relative error. Lengths past the stated upper cutoff can be covered by blocks of length about \(X^{0.9}\) with one negligible remainder: Corollary 1.3 of the same paper applies uniformly to those blocks, so delivers the needed prime asymptotic without exceptional centers. 

Take \(L=(\log X)^A\) with \(A>k/(k-1)\), and first work on a multiplicative mesh of step \(1+1/\log X\) for \(H\). There are \(O((\log X)^2)\) mesh values. For each \(d\le L\) the interval at \(x/d\) has length \(H/d+O(1)\), still above the threshold with a fixed margin, and its lower endpoint exceeds \(z\). The integer replacement of \(x/d\) costs at most \(O(1)\) in prime count. An exceptional left endpoint in \([X/d,2X/d]\) pulls back to at most \(d+O(1)\) centers; the union over \(d\le L\) and the mesh is \(o(X)\). Monotonicity then removes the mesh. Uniformly on good centers and \(d\le L\) this gives
\[
 B_d(x,H)=(1+o(1))\,\frac{H}{d\log X}.
\]
For finitely many fixed \(c\in(0,1]\) the same proof gives the corresponding bin in \((x,x+cH]\) with a factor \(c\).

## No sieve estimate is needed for large bins

Always \(B_d\le H/d+1\), since its integers are multiples of \(d\). There are at most \(H\) nonempty bins. Thus
\[
 \sum_{d>L} B_d^k \ll_k H^k L^{1-k}+H=o((H/\log X)^k).
\]
For \(d\le L\) the bins grow uniformly; passing to falling factorials changes the leading asymptotics by \(o(1)\). This proves the collision rate and total variation statement, with the same negligible tail. To recover the rescaled offset coordinates, impose separate upper bounds \(c_iH\) and use the finite family of restricted small-bin counts. Their products give the extra \(\prod_i c_i\) factor. Excluding repeated samples subtracts at most \(O_k(B_d^{k-1})\) per small bin, negligible compared with the available products for fixed positive \(c_i\).

This result moves the zeta law to the same square-root precision at which an individual translated offset tuple is a prime-tuple detector. The distinction is that sampling many choices of offsets *within* a short window lets the one-point prime theorem and bin moments replace a fixed-shift correlation theorem.
