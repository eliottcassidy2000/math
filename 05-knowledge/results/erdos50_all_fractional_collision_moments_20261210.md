# A quantitative address-agreement bound for totient collisions

**PROVED**, for nonzero vector marks drawn from a fixed finite rational list, including residue marks. The [integer replica laws](erdos50_marked_totient_replica_collision_law_20261210.md) determine the real moments of order at least two by size bias. The fractional gap has [concurrent cube-norm proofs](erdos50_totient_fractional_collision_all_real_orders_20261210.md). The distinct estimate here is quantitative: close pairs with genuinely different small-prime addresses have arbitrarily small inverse-logarithmic probability if the cutoff is reduced by a fixed log power. A random rational-height bound yields a rate in the real collision moments. This does not address the \(O(h)\) finite-positive-slope problem in Erdős #50.

Let \(W=\sum_p w_p B_p v_p\), \(w_p=-\log(1-1/p)\), with independent \(\Pr(B_p=1)=1/p\), and let \(\mu\) be its law. For any fixed norm and any real \(q>1\),
\[
 \lim_{h\downarrow0} \bigl(\log(1/h)\bigr)^q
        \mathbb E\bigl[\mu(B(W,h))^{q-1}\bigr]
   =e^{-q\gamma}\prod_p\left(1+(p-1)^{-q}\right).
\]
More precisely the scaled moment equals this constant plus \(O_q((\log\log(1/h))/\log(1/h))\), with constants also depending on the finite mark list. The result is uniform neither as \(q\downarrow1\) nor in the rational mark denominators.

## 1. Off-address close pairs have a power-saving budget of any fixed order

Write \(\ell=\log(1/h)\). For each prescribed \(A>0\) there is a fixed \(B>0\) such that, with \(K=h^{-1}\ell^{-B}\),
\[
 \Pr\bigl(\|W-W'\|\le h,\ B_p\ne B'_p
                   \text{ for at least one }p\le K\bigr)
       =O_A(\ell^{-A}).
 \tag{1}
\]
Here \(W'\) is an independent copy. The proof in fact works for any fixed number \(k\) of copies becoming close, by using their difference vector. That vector can be written as \(\sum_p w_p C_p v_p\) in the tensor sense, with a finite list of nonzero directions; a prime is active iff its copies disagree. Its activity probability is \(k/p+O_k(1/p^2)\).

Set \(Q=\ell^D\), with \(D\) as large as needed. Partition \((Q,K]\) into dyadic blocks \((P,2P]\), truncated at the last end, and classify by the **last nonempty block**. Fix all values outside that block. Inside it arbitrary multiplicity is allowed: expose a specified set \(S\) of all active locations except one, with all their coefficient types, but do not expose the final location. For each fixed \(S\) with its types and for each direction of the final term, fitting the target ball permits only \(O(1+hP^2)\) candidate prime indices, since \(w_p\) is monotone with successive integer-index spacing \(\gg P^{-2}\) throughout the block. Each candidate has probability \(O_k(1/P)\). The union bound over \(S\) with its types costs only
\[
 \prod_{P<p\le2P}\bigl(1+\Pr(p\text{ active})\bigr)=O_k(1);
\]
dropping the zero requirements on the rest of the block only enlarges the upper bound. Every nonempty block event is accounted for: from the actual active set remove any one member to form a candidate \(S\). This is why no separate loss from multiple-hit or no-singleton blocks is needed.

By independence the no-later-activity requirement contributes \(O_k((\log(2P)/\log K)^k)\) by Mertens and the convergent \(p^{-2}\) corrections, with the same bound when the block reaches \(K\). The conditional ball bound was uniform in the outside values, so these factors multiply. Summing the geometric blocks gives
\[
 O_k\!\left(\frac{(\log Q)^k}{Q(\log K)^k}+hK\right).
 \tag{2}
\]
This handles all collisions with at least one active prime in \((Q,K]\).

If that middle interval is empty and some prime \(p\le Q\) is active, the rational-mark assumption gives a quantitative separation of the prefix. Let \(H_Q=\sum_{p\le Q:\,p\text{ active}}\log p\). With probability \(1-O(\exp(-c\ell/\log Q))\), \(H_Q\le c_0\ell\), where \(c_0>0\) may be as small a fixed constant as desired (with a corresponding \(c>0\)). Indeed at exponential moment parameter \(1/\log Q\),
\[
 \log \mathbb E e^{H_Q/\log Q}
 \ll_k \sum_{p\le Q}\frac{e^{(\log p)/\log Q}-1}{p}
 \ll_k \frac1{\log Q}\sum_{p\le Q}\frac{\log p}{p}
 \ll_k 1.
\]
Clear the fixed mark denominators. A coordinate of the active prefix is a fixed rational multiple of the logarithm of a rational number; it is nonzero in at least one coordinate by the largest differing prime argument. In that coordinate the integer numerator and denominator before reducing are bounded by \(\exp(C H_Q)\), for a fixed \(C\) depending only on the marks and number of copies. A nonzero logarithmic difference is therefore at least \(\exp(-C H_Q)\), by the mean-value bound on the logarithms of distinct positive integers. Including the fixed norm and denominator comparison, for small \(c_0\) the prefix gap is \(\gg h^{1/4}\). The tail beyond \(K\) has expected norm \(O_k(1/K)\), so correcting that gap to within \(h\) costs \(O_k(h^{-1/4}/K)\), exponentially small in \(\ell\). The exceptional-height probability is smaller than every power of \(\ell^{-1}\) when \(Q=\ell^D\). Taking \(D,B\) large in (2) proves (1).

## 2. Fractional powers: bound the error before taking the power

Put \(t=q-1>0\). Given \(W\) together with its Bernoulli coordinates, let \(f_h=\mu(B(W,h))\), and let
\[
 g_K=\Pr(B'_p=B_p\text{ for every }p\le K\mid (B_p)_p).
\]
Let \(b_h\) be the conditional probability of landing in the ball with some disagreement through \(K\). Then \(f_h\le g_K+b_h\) and \(\mathbb Eb_h=O_A(\ell^{-A})\). If \(0<t<1\), subadditivity and Jensen give
\[
 \mathbb E f_h^t\le\mathbb E g_K^t+\mathbb E b_h^t
                \le\mathbb E g_K^t+(\mathbb E b_h)^t.
\]
Choose \(A\) so that \(At>q\). For \(t\ge1\), the analogous upper bound follows from Minkowski and \(b_h^t\le b_h\), with \(A>q\). This explicitly controls the small-local-mass region that size-biased weak convergence alone does not bound.

For the matching lower bound use \(L=h^{-1}\ell^B\), and define \(g_L\) the same way. The tail past \(L\) of \(W\) has norm at most \(h/2\) with probability \(1-o(1)\), independently of its prefix; the same is true of \(W'\), even after matching prefixes. On that good source-tail event \(f_h\ge(1-o(1))g_L\). Hence \(\mathbb E f_h^t\ge(1-o(1))\mathbb E g_L^t\).

At either cutoff \(U=K,L\), independence gives exactly
\[
 \mathbb E g_U^t
  =\prod_{p\le U}\bigl((1-1/p)^q+p^{-q}\bigr)
  =\prod_{p\le U}(1-1/p)^q
     \prod_{p\le U}\left(1+(p-1)^{-q}\right).
\]
The second product converges for \(q>1\); the first is given by Mertens, and \(\log K,\log L\sim\ell\). The standard quantitative Mertens product has relative error \(O(1/\log U)\), and the omitted correction Euler product has error \(O_q(U^{1-q})\). Here \(\log U=\ell+O(\log\ell)\); choosing the error powers above with one additional power of \(\ell\) to spare gives the displayed rate. Also by (1) and the integer collision order, for every fixed \(J\) one can choose a fixed \(B\) so that the conditional probability of a mismatch before \(h^{-1}\ell^{-B}\), given a close \(k\)-tuple, is \(O_{J,k}(\ell^{-J})\).

## Archive provenance and limits

The [October cancellation reading](oai2_openai_math_second_reading_20261006.md) suggested retaining one explicit witness rather than inferring cancellation from a coarse projection; the [November birth-tomography session](sum_product_birth_tomography_20261130/README.md) separated counting arrivals from recovering their addresses; the [December finite-prime tangent reduction](erdos50_weighted_tangents_20261207/README.md) emphasized that truncation errors must be paid at the intended observable's scale. Here the extra control is a rational height bound for the random prefix, and not a deterministic spacing assertion for all primes through \(K\).

**Next test:** extend the off-address saving to irrational marks with a quantitative address-height separation, or determine what observable replaces this fixed-\(q\) asymptotic as \(q-1\) shrinks with \(h\). The same estimate does not reach the derivative problem.
