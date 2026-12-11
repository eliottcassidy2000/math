# All depths have the same Fibonacci maximal-fiber entropy

2026-12-11 · Hadamard. This complements the depth-specific classification of maximizing targets. Take \(s\ge1\) trit-map steps, with \(n\ge1\) cyclic positions, and write \(P_s(w)\) for the multiplicity of a labeled target \(w\). For all \(s,n\),
\[
   F_{n-1}+F_{n+1}\ \le\ \max_w P_s(w)\ \le\ 2^{s-1}F_{n+2}.
\]
In particular the maximal-fiber exponential base is exactly \(\phi\) at **every depth**, and uniformly for any depth schedule \(s=o(n)\). This does not claim the particular maximizer stays homogeneous at arbitrary finite lengths.

## The last seam bit carries the entire branching budget

Use the \(2^s\)-state stacked predecessor transfer. At one target letter, \(x^0\) and its second bit are known; current seam state is \(x^1,\ldots,x^s\), and next seam state is \(y^1,\ldots,y^s\). Either the top union condition fails or the xor equations force each of \(y^1,\ldots,y^{s-1}\). The only possible choice is \(y^s\) and is subject to
\[
                x^s\le x^{s-1}\oplus y^s.
\]
When the last current bit is 0 there are at most two successors, one of each last-bit type. When it is 1 there is at most one, of either type. This description holds for all letters and all depths. In particular \(r(x)=\phi^{-x^s}\) is a common positive row weight with \(M_a r\le\phi r\) for all three transfer matrices, since \(1+\phi^{-1}=\phi\) and \(1=\phi\phi^{-1}\).

For a sharper finite trace bound, fix the desired final last-bit type, and let \(U_\ell,V_\ell\) be universal upper bounds on the number of open paths of length \(\ell\) from last-bit type 0,1 respectively, ignoring all other final coordinates. Starting from \((1,0)\) for a final 0, and \((0,1)\) for a final 1, the branching rule iterates
\[
 (U,V)\longmapsto (U+V,\max(U,V)).
\]
In both cases the bounds at \(\ell\ge1\) are \((F_{\ell+1},F_\ell)\), since the first step makes them \((1,1)\). Closing the other \(s-1\) coordinates can only lower the count. Sum over the \(2^{s-1}\) starting states of each last-bit type. The resulting trace bound is \(2^{s-1}(F_{n+1}+F_n)\), as claimed.

For the lower bound, the all-2 target at one step has the cyclic independent-set fiber of size \(F_{n-1}+F_{n+1}\). This comes from choosing last bits with no adjacent ones when the top first bit is constantly 1. Thereafter the all-1 and all-2 outputs alternate deterministically, so every one of those bottom words is still counted in one common fiber at every depth. The same argument shows the joint spectral radius of the three \(s\)-step seam matrices equals \(\phi\): the common row norm is at most \(\phi\), and the appropriate homogeneous letter has traces bounded below by the Lucas numbers.

## Consequences for moments

At fixed \(s\) every positive real moment of order \(p\) has exponential bounds, in the \(n\)-th root sense, between \(\phi^p\) and \(3\phi^{p-1}\) for \(p\ge1\), or between \(\phi^p\) and \(3\phi^p\) for \(0<p<1\). The \(p\ge1\) upper bound uses total multiplicity \(3^n\), times the largest fiber to power \(p-1\); the other uses the number of possible targets at most \(3^n\). Thus at high moment order, the growth base per moment converges to \(\phi\) uniformly in fixed depth. For collisions at any fixed depth the exponential base is at most \(3\phi\), compatible with the earlier strict two- and three-step increases.

The companion replay checks the finite upper and lower bounds against direct evolution for every trit word through length 10 and depths 1–8. The proof does not depend on a depth cutoff.