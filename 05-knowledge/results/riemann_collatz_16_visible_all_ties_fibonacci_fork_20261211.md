# One recurrent fork in the complete 16-visible Collatz tight graph

December 11, 2026. The [canonical stationary 16-visible policies](shannon_collatz_16_visible_policy_attractor_20261211.md) lead to one cycle of 86 strips. Keeping **all** optimal reveals and all tied optimal gaps changes that picture: the entire tight graph has two isolated-in-their-components 43-cycles and a 117-state strongly connected component with **one** recurrent fork. At the fork the two first-return words have lengths 43 and 86 and different first revealed lifts. Thus the all-ties answer is not eventual periodicity, but its full nonperiodic freedom has an exact Fibonacci growth rate.

This is the fixed positive-sign inverse readout game at 16 visible digits, not a Collatz convergence or descent result.

## Full labeled census

The retained precision is \(d=15\). Use the reverse-doubling order of the [ordinary replay](gauss_collatz_16_visible_exact_90_over_43_20261211.md), with \(M=3^{15}\), \(K=2M/3=9{,}565{,}938\) retained states, and \(3K\) reveal positions. Index a reveal position \(j\) by retained state \(j\bmod K\) and lift \(\lfloor j/K\rfloor\). A preceding legal offer position \(a\le j\) has gap \(j-a+1\) and its ordinary replay successor. Thus labels record both reveal and gap, not only the next state.

Let \(\Phi\) be the pointwise minimum of the 43 phase arrays
\[
         43V_n-90(n-283),\qquad 283\le n<326 .
\]
The replay first verifies \(V_{326}=V_{283}+90\) entry by entry. For this particular choice the minimum is already fixed by the scaled Bellman operator minus 90: the replay checks \(F_{43}(\Phi)=\Phi+90\) at all states, with no relaxation sweeps needed. Then along the reverse scan, minimize \(\Phi(\mathrm{succ}(a))-43a\) over preceding offers, retaining *every* minimizer. At reveal \(j\) include all those labeled edges exactly when adding \(43(j+1)\) gives \(\Phi(j\bmod K)+90\). The warm starting scan can use \(\lfloor\operatorname{span}(\Phi)/43\rfloor+6\) earlier positions: there is an offer within four gap steps and any older candidate beyond the warm bound is strictly dearer. This is why the enumeration has no guessed gap cutoff.

The [standalone exact replay](https://github.com/eliottcassidy2000/math/blob/667d4e4a25ddb4942c60730d253acc0350a61fbb/04-computation/experiments/collatz_16_visible_all_tight_scc_20261211.cpp) gives \(9{,}905{,}862\) labeled edges. Outdegree 1, 2, 3, 4 occurs at \(9{,}229{,}892,\ 332{,}182,\ 3{,}850,\ 14\) states, respectively. The SCC sizes are:
\[
\begin{array}{r|l}
 9{,}565{,}735 &\text{singleton components, no loops}\\
 2 &\text{43-state directed cycles}\\
 1 &\text{117-state component: 116 internal outdegrees one, one internal outdegree two}.
\end{array}
\]
Singleton loops are excluded also by the 43-color clock \(43e+\Phi(s')=90+\Phi(s)\). In the 117-state component the unique internal branching state is index \(6{,}099{,}928\) in the replay order. Following either branch until its first return gives:
\[
\begin{array}{c|ccc}
 &\text{first lift}&\text{length}&\text{total gap cost}\\\hline
\text{one branch}&0&86&180\\
\text{other branch}&1&43&90 .
\end{array}
\]
The replay prints both full labeled words. This counts existing SCCs, not just attractors of a tie-breaking rule. It gives a contrasting result to the [eight-visible all-ties graph](hadamard_collatz_eight_visible_all_tight_paths_20261211.md), where there is no recurrent fork.

## Exact growth and a 3-adic dimension

Let \(\phi=(1+\sqrt5)/2\) and \(\lambda=\phi^{1/43}\). At the fork, concatenations of complete return words of length \(43m\) correspond to ordered compositions of \(m\) into 1's and 2's. Their number is \(F_{m+1}\), with Fibonacci initial values \(F_1=F_2=1\), and generating function \(1/(1-z^{43}-z^{86})\) in the strip variable. Thus the maximum exponential growth of labeled walks is exactly \(\lambda\). For the upper bound any walk visits the components in a directed acyclic order, the two simple cycles contribute only geometric series with radius one, and there can be only one visit to the positive-entropy component. Its partial entry/exit paths have bounded length aside from full returns. Equivalently, convolution with the polynomial walk counts from the remaining components changes only the constant on the \(\lambda^n\) bound.

A prescribed legal \(n\)-strip transcript from a retained state determines a single starting residue modulo \(3^{d+n}\). Indeed the inverse-strip relation is \(x'=(2^e x-1)/3\), so fixing \(x'\) modulo \(3^r\) fixes \(x\) modulo \(3^{r+1}\) because \(2^e\) is a unit. Different complete return concatenations of the same strip length give distinct residues: at the first different branch the immediate lifts differ although the starting retained state is the same. Taking \(n=\lfloor\log_3 X\rfloor\) now shows
\[
   \#\{1\le x\le X:\ x\text{ admits any mutually tight run of }n\text{ strips}\}
       =O(X^\beta),\qquad
   \beta=\frac{\log\phi}{43\log 3}=0.0101864623\ldots .
\]
Here "tight" refers to the explicitly replayed common potential, and all ties may be chosen with full knowledge of the seed. In a complete residue window the exponent is sharp along \(n=43m\), by the distinct Fibonacci cylinders from the fork. This is stronger than counting low-departure trajectories around one policy; it allows both players all tied actions in the chosen common frame.

For infinite 3-adic addresses, the two return words act on the fork cylinder by inverse affine similarities of contraction ratios \(3^{-43},3^{-86}\). The images are disjoint because of the distinct first lifts. The Hausdorff dimension there is exactly \(\beta\): the disjoint-branch similarity equation is \(3^{-43\beta}+3^{-86\beta}=1\). This is the usual [self-similar construction](https://maths-people.anu.edu.au/~john/Assets/Research%20Papers/fractals_self-similarity.pdf), or follows directly by assigning branch cylinder masses \(3^{-L\beta}\) and using the 3-adic cylinder metric. All states outside the fork contribute at most countably many affine copies of this set and eventually-periodic addresses, since an infinite walk ultimately stays in one SCC. So the whole tight-address set has that dimension.

The fork's nonperiodic addresses show why just generalizing the stationary rational-shadow proof would fail. The result confines the obstruction to a very thin, explicit two-word system, but does not decide whether it contains any positive integer that can remain tight forever. Compare the [nonstationary repetition lower bound](https://github.com/eliottcassidy2000/math/commit/254fa22f0e4ef6cef35fc979105fe16d26baa1f1): Fibonacci branching supplies genuine complex words; cylinder sparsity is not the same as ruling out all integer addresses.
