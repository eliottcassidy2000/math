# A sharp exponent for the size of a blind Hart probe menu

A probe is an arbitrary pair (k,t) of a positive multiplier and a nonnegative integer midpoint offset. On input N it tests whether
\[
a=\lceil\sqrt{kN}\rceil+t,\qquad a^2-kN=b^2
\]
gives a proper gcd with N at one of a±b. The menu may be placed sparsely, skip any number of offsets, and grow with the input *scale* Y, but is fixed over the scale before reading a particular N. Suppose k≤Y^A for fixed A. Take distinct primes Y≤q<r≤2Y, N=qr.

**Theorem.** For a menu of T probes the fraction of these products covered is at most
\[
C\,\frac{(\log Y)^2\,D_A(Y)}{Y}\left(\sqrt Y\,T^{3/4}+T\right),\qquad
D_A(Y)=\max_{k\le Y^A}\tau(k)=Y^{o(1)}.
\]
In particular every menu of size \(O(Y^{2/3-\epsilon})\) covers a vanishing fraction. Conversely one explicit fixed menu of \(O(Y^{2/3})\) probes covers **all** of these products. Thus the optimal exponent for the **number of physical square tests**, even with arbitrary missed offsets and polynomially large multipliers, is 1/3 in N. This is not an adaptive factoring lower bound; it also does not say these semiprimes occur at the live fold's hot positions.

## The reverse shell

Success implies that one factor of kN is uq and the other vr for some uv=k: a proper gcd places one of q,r on one side without the other, so after ordering the two sides by which prime they contain the representation holds even if k is itself divisible by q or r. Fix q,u,v. In the real variable r define
\[
h(r)=\frac{u q+v r}{2}-\sqrt{kqr}
      =\frac{(\sqrt{u q}-\sqrt{v r})^2}{2}.
\]
The midpoint test at offset t can only pass if \(h(r)\in[t,t+1)\). Parity and the proper-gcd check can only shrink this necessary condition. On the entire interval [Y,2Y] the curvature is
\[
h''(r)=\frac{\sqrt{kq}}{4r^{3/2}}\gg \sqrt k/Y.
\]
No assumption that r is near the minimum of h is needed.

For B_k selected offsets the union of their target intervals has measure B_k. On each of the at most two monotone branches the preimage has length \(O(\sqrt{Y B_k} k^{-1/4})\). To see this, integrate the absolute derivative over the preimage: after parametrizing distance in the direction toward increasing absolute derivative, it grows at least as fast as the displayed lower curvature. Among measurable subsets of a fixed length, the integral is minimized by placing the subset at the start of that branch. The preimage is a union of at most \(2B_k\) intervals, so inclusive rounding costs at most \(O(B_k)\) integer points. Summing over the \(\tau(k)\) possible splits, for fixed q the number of eligible integer r is at most a constant times
\[
D_A(Y)\left[\sqrt Y\sum_k k^{-1/4}\sqrt{B_k}+\sum_k B_k\right].
\]
Split at k=T. Below T, Cauchy–Schwarz and \(\sum_{k\le T}k^{-1/2}=O(\sqrt T)\) give \(O(T^{3/4})\) for the first sum. Above T use \(\sqrt{B_k}\le B_k\) and \(k^{-1/4}\le T^{-1/4}\). Count q with the prime number theorem and divide by the \(\asymp Y^2/\log^2Y\) distinct products. This already gives the stronger prefactor log Y (the theorem's log²Y also follows using only the trivial count of q). The usual subpower divisor bound follows directly: for any fixed η>0, \((a+1)\le p^{\eta a}\) at all sufficiently large p; each of the finitely many smaller primes incurs only a fixed multiplicative loss. The same coverage bound holds in expectation for a randomized menu independent of the product conditioned on the scale.

## Matching menu with no access to the factors

Let B=\(\lceil Y^{1/3}\rceil\). Dirichlet's pigeonhole argument on the fractional parts of \(0,r/q,\dots,B r/q\) supplies \(1\le v\le B\), \(u\le 2B+1\), with \(|u q-v r|\le q/B\). Double the two factors so the midpoint is integer: use \(k=4uv\), \(a=u q+v r\), and \(b=|u q-v r|\). For Y large this is a proper gcd because u,v are smaller than q,r. Also
\[
0\le a-\sqrt{kN}
=\frac{b^2}{a+\sqrt{kN}}
\ll\frac{Y}{B^2\sqrt k}.
\]
Thus choose every \(k\le C B^2\), with offsets \(0\le t\le C Y/(B^2\sqrt k)\). There are \(O(B^2+Y/B)\) tests in this explicitly tapered menu. This is the difference-of-squares geometry of [Lehman's original method](https://doi.org/10.1090/S0025-5718-1974-0340163-2); the new comparison here is a converse for a sparse menu with unrestricted offsets and no assumed rectangular search schedule.

## Nearby results and exact replay

- [Rational-neck root rule](https://github.com/eliottcassidy2000/math/blob/f9a06cdfb51dc860e4ed5b8454f7580cf2416d33/research/gilbreath_hart_rational_neck_exact_first_multiplier_20261214.md) prices the first successful multiplier. Here the object being priced is the number of named tests.
- [Multiplier versus contiguous midpoint tradeoff](https://github.com/eliottcassidy2000/math/blob/7fa4ced9990f540d2dd649b3d44b5e2dbd32feef/research/gilbreath_balanced_semiprime_worst_case_multiplier_square_root_barrier.md) prices the rectangle dimensions under a worst-case input. It does not by itself price sparse menus.
- The two-integer axes are the same kind of marked lattice as the [identified Berggren lattice contents](https://github.com/eliottcassidy2000/math/commit/aac2aee21f1cca89a548a276d94b299b1c971325). Here the usable mixed mark is the factorization k=uv together with the center band, not either count alone. A source of genuinely adaptive gain would have to condition the menu on *information on the input*, rather than picking a clever arrangement of an input-independent set.
- Exact replay checked 166,474 probes including 37 successful proper-gcd hits at multipliers divisible by an input factor; zero disagreements with the split-midpoint identity. The Dirichlet midpoint bound passed every one of 1,081 prime pairs at Y=300. The asymptotic lower bound is a proof, not a fit to the replay.
