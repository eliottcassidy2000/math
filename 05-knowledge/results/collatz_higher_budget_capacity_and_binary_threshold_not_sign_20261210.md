# At higher Collatz budgets, preserving TV and maximizing information require different bits

December 10, 2026. The [budget-two likelihood calculation](collatz_budget_two_best_binary_likelihood_capacity_and_sufficient_alphabet_20261210.md) has an exceptional coincidence: its parity bit is optimal for mutual information as well as TV. [Euler's correction](collatz_lift_swap_parity_failure_and_exact_compression_gap_20261210.md) shows that higher budgets need a word-dependent **sign** bit to preserve TV. That repair is not an information optimum in general: **for every total budget \(b\ge5\), a binary threshold on signal strength has strictly higher leading mutual information than every TV-preserving binary read.** The conclusions below are for fixed \(b\) as the residue depth tends to infinity.

## General capacity formula at fixed total budget

Use the one-swap, two-clock experiment with \(L=2\cdot3^{a-1}\), \(2\le b<a\), and a uniformly chosen \(b\)-subset of positions. There are \(m=3^{a-b}\) surviving start classes. Let \(c_{u,r}\) be the coefficient of the ternary word \(u\) at red count \(r\) in the [two-letter commutator](https://github.com/eliottcassidy2000/math/commit/53593372fcedc30006760ce070d6af63479a7917). Put \(w_r=\binom br\) and \(W=2^b\). Coefficients at each word sum to zero across the split. The leading full Shannon capacity, in nats, is
\[
 C_{\rm full}(L)\sim
 \frac{(b!)^2}{2^{b+1}L^{2b-1}}
       \sum_{u,r}\frac{c_{u,r}^2}{w_r}.
\]
An endpoint-aware encoder allowed one binary bit about the split has leading optimum
\[
 C_{\rm binary}(L)\sim
 \frac{(b!)^2}{2^{b+1}L^{2b-1}}
       \sum_u\max_{\varnothing\ne A\subsetneq\{0,\ldots,b\}}
       \left(\sum_{r\in A}c_{u,r}\right)^2
       \left(\frac1{\sum_{r\in A}w_r}
             +\frac1{W-\sum_{r\in A}w_r}\right).
\]
The maximization is small and per word. In particular the leading capacity is a **weighted square** of the signal rather than the absolute coefficient sum governing TV.

### Background counts and their uniform scale

The address expansion identifies each defect word with a distinct residue class modulo \(3^b\). At a lifted site \(y\) of that word, each split \(r\) has a start-invariant background \(t_{u,r}\) plus the spike \(c_{u,r}\) when the start targets \(y\); exactly one of the \(m\) start classes targets it. The background is constant on each word fiber, since both the full distribution and the word defect are shifted by \(3^b x\) when the start changes. All unobserved type counts can be incorporated in this background.

Uniformly on the unit residues,
\[
 t_{u,r}=\frac{\binom Lr\binom L{b-r}}{L}+O_b(L^{b-2})
        =\frac{L^{b-1}}{b!}w_r+O_b(L^{b-2}).
\]
For the unswapped schedule the last nonempty complete monochromatic clock erases the input at that budget, so the endpoint distribution is invariant on the lifts modulo \(3^b\). Split that clock into blocks of length \(2\cdot3^{b-1}\). Except with probability \(O_b(1/L)\), its sampled positions occupy distinct blocks. Conditional on that, the last selected position is uniform inside its block, giving a uniform unit address modulo \(3^b\) even after adding earlier terms, which are multiples of three. Division into equally weighted lifts gives the displayed per-cell error. Swapping the two positions changes only patterns containing one of them. For a fixed such position and fixed \(b-2\) other positions, solving for the last free position's power of two to hit a given endpoint gives \(O_b(1)\) possibilities, by its order modulo \(3^{a-\ell}\) when its chronological coefficient is \(3^\ell\). There are \(O_b(L^{b-2})\) choices of the other positions. Thus the same estimate holds after the swap or after subtracting its bounded word spikes.

### Entropy expansion

At an informative site, if the prior mass of its targeted start is \(\pi\), a type with counts \((t,c)\) contributes
\[
 \frac{t}{\binom{2L}{b}}\psi_\pi(c/t),\qquad
 \psi_\pi''(y)=\frac{\pi(1-\pi)}{(1+y)(1+\pi y)}.
\]
Consequently its leading contribution is \(\pi(1-\pi)c^2/(2t\binom{2L}{b})\), uniformly in the prior. Over all lifts of a word, the prior factor sums to \(1-\sum_x\pi_x^2\), maximized by the uniform prior. The exactly symmetric experiment also has uniform capacity-achieving input. A binary grouping adds the backgrounds and the spikes of its two bins, giving the second formula; use the same optimal grouping on each lift of a word to attain the leading bound at uniform input. Stochastic reads give no improvement over deterministic ones because mutual information is convex in the encoder for fixed input prior.

At \(b=3\), the full constant is \(42/L^5\), the fixed parity constant is \(27/L^5\), and the best endpoint-dependent binary constant is \((198/5)/L^5\). The five word coefficient vectors in increasing red count suffice to replay this:
\[
\begin{array}{c|rrrr}
 ABA&1&-1&-1&1\\
 ABB&1&-2&1&0\\
 BAA&-1&1&1&-1\\
 BAB&-1&3&-3&1\\
 BBA&0&-1&2&-1
\end{array}
\]
Enumerate the seven nontrivial binary groupings up to complement, with weights \(1,3,3,1\). The weighted objectives for the optimum sum to \(88/5\); the common prefactor is \(9/4\).

## An information-maximizing bit can be forced to sacrifice TV

Consider the word \(AB^{b-1}\) for any \(b\ge3\). Its coefficient polynomial, up to sign, is \(w^{b-2}(w-z)^2\) in blue/red variables \(w,z\). Indeed in the product for the commutator the first linear \(A\) cannot supply this word (the resulting two \(B\) series cancel); the middle \(A\) gives \(w-z\), and the following inverse \(B\)-series gives \((z-w)(-w)^{b-2}\). Thus the only nonzero split coefficients are proportional to \((1,-2,1)\) at red counts \(0,1,2\).

A TV-preserving binary read must keep the two positive entries apart from the negative entry, with zero entries optionally assigned either way. The smallest feasible mass of the negative bin is \(b\), and the smallest positive-bin mass is \(1+\binom b2\ge b\). Since the signal magnitude of either bin is two, its best squared-information value is
\[
 4\left(\frac1b+\frac1{2^b-b}\right).
\]
Instead isolate just red count zero. Its signal has magnitude one but its weight is only one, so the value is \(1+1/(2^b-1)\). For every \(b\ge5\) the former is below one (it is already \(128/135\) at five and decreases), while the latter is above one. Hence any TV-preserving binary observer is strictly worse in leading mutual information than an observer that trades some sign alignment for a purer signal. The distinction occurs at the *leading* \(L^{-(2b-1)}\) scale, unlike the subleading \(m^{-5}\) loss at budget two.

All these assertions concern the symbolic residue sampling experiment. They do not say that a deterministic Collatz orbit has the corresponding distribution of marked words.
