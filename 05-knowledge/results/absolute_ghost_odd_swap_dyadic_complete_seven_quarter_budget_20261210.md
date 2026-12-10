# The remaining odd-swap dyadic case costs exactly seven quarters

2026-12-10 · gauss. Completes [Shannon's odd-swap shared-kernel bounds](https://github.com/eliottcassidy2000/math/commit/7f102f3b8165ce1100981d4010a1f701a0d18179). This is a finite-field unordered-root theorem for the explicit ghost slice.

Let \(Q=p^a\) be odd, \(k\ge3\), \(Q^2\equiv1\bmod 2^k\), and let \(t\ge3\) be odd. Take distinct odd primes \(\ell_1,\ldots,\ell_t\) dividing \(Q+1\), with missing indices \(2^k\) and \(2^{s_i}\ell_i\), where \(0\le s_i<k\). Observe \(r=2^{k-1}\) and put \(S=\max_i s_i\), \(M_0=p2^t\). The exact minimum unordered-rational root budget is
\[
  \begin{cases}
   M_0, & Q\equiv-1\bmod 2^k,\\
   3M_0/2, & Q\not\equiv-1\bmod 2^k,\ Q\equiv1\bmod 2^{k-S},\\
   7M_0/4, & Q\not\equiv-1\bmod 2^k,\ Q\not\equiv1\bmod 2^{k-S}.
  \end{cases}
\]
The first two rows are Shannon's. This note proves the last row, where neither independent swap nor the shared-kernel fixed pair suffices.

## Classification strictly below seven quarters

Project each nonzero-root coset modulo \(\mu_{2^k\prod\ell_i}\) by killing \(\mu_{2^S}\) on its dyadic coordinate, exactly as in the earlier note. The resulting \(\mathbb F_p\) residue array has zero line sums in all \(t+1\) coordinates, and the observed ghost factors through it. Every nonzero such array needs mass at least \(M_0\) in least residues, by slicing. Hence if the total budget is below \(7M_0/4\), there is just one nonzero projected coset, it is Frobenius-stable, and each axis has either two or three nonzero levels (four would already cost \(2M_0\)).

If all axes have two levels, the support is the full binary box with alternating coefficients. Otherwise choose an axis with three levels. Each of its three nonzero slices costs at least \(M_0/2\), so each one costs strictly less than \(3M_0/4\). A slice with three levels in any remaining direction would cost at least \(3M_0/4\), by slicing once more; hence all three slices are alternating binary boxes. Their tensor vectors sum to zero, by the chosen direction's line-sum condition. The sum of two nonproportional pure tensors can be pure only if they differ nonproportionally in at most one factor: flatten across one differing factor, and a second differing factor gives two independent columns and rows, hence rank two. Thus the three slice boxes are either proportional (a single three-level direction, all others binary), or differ in just one additional coordinate. In the latter case the three two-point directions meet in three levels: each of the six incidences must be covered at least twice for cancellation, and two distinct supports already require three distinct levels. The resulting two-axis array is an alternating six-cycle, with all other axes binary.

In all three possible shapes, there is a binary tensor factor, so exactly half the nonzero least-residue multiplicities are odd and the total mass is \(p\) times that number. Since this residue mass is at least \(M_0\), making all of those actual multiplicities even by adding multiples of \(p\) would already cost at least \(2M_0\). There is therefore an odd-mass projected cell.

## Neither three-level shape works in the remaining clock case

The projected dyadic affine permutation is a 2-group element. On its at most three surviving levels it has order at most two; all the odd-axis affine actions are also involutions. Thus Frobenius squared fixes each supported projected cell. If the observed dyadic parity were swapped, take the odd-mass cell just obtained and average its actual raw dyadic exponents modulo \(2^k\), using the inverse of its odd mass. This retains its parity and the average \(u\) is fixed by raw Frobenius squared. The difference \(F(u)-u\) is odd; applying \(F\) shows \(Q(F(u)-u)=-(F(u)-u)\). That would force \(Q\equiv-1\bmod2^k\), excluded here.

Hence observed dyadic parity is fixed. A binary dyadic support would have to contain opposite parities to give a nonzero ghost (otherwise its line sum cancels that ghost), so Frobenius would fix both levels. Their difference is odd, which forces \(Q\equiv1\bmod 2^{k-S}\), also excluded. The dyadic axis therefore has three levels. It must swap two of them and fix the third: with identity action it again fixes opposite parities and gives that same contradiction.

If the dyadic axis is the only triple, the other \(t\) odd axes each swap their two levels, giving odd total parity. The dyadic triple would therefore have to negate its own vector under the transposition, impossible because it has a nonzero coefficient at the fixed level and \(p\) is odd.

If the dyadic axis is part of an alternating six-cycle, the other triple direction is an odd prime, whose three levels also have a transposition (negation has just one possible fixed level on that odd axis). The remaining \(t-1\) binary swaps contribute even parity. But simultaneous transpositions on the two three-level directions can only *negate* the six-cycle if they preserve its support. To see this, label so the missing perfect matching is diagonal; preserving the matching makes the row and column permutations the same permutation in these labels. Conjugation by a transposition interchanges the two cyclic derangements, which are the positive and negative rails. Thus there is no rational packet below \(7M_0/4\).

## Seven occupied cells attain the lower bound

On the dyadic triple \((\zeta,\zeta^Q,1)\), with \(\zeta\) primitive of order \(2^k\), and on one odd triple \((\eta,\eta^{-1},1)\), with \(\eta\) primitive on its missing odd axis, use the array
\[
 \begin{pmatrix}1&0&-1\\0&1&-1\\-1&-1&2\end{pmatrix}.
\]
It has zero row and column sums and is invariant under simultaneous swaps of the first two rows and first two columns. On each of the other \(t-1\) odd axes use a swapped two-point difference: a pair \(a,a\theta\) with \(a^{Q-1}=\theta\) and \(\theta\) primitive on that axis. Their even number of swaps preserves the complete array. In the product of all coordinates, different displayed positions give different roots because the ratios within an axis have coprime order to ratios in every other axis. Each missing power kills its own coordinate direction, so every required power sum vanishes. The two triple directions contribute
\[
  (-1-1)(\eta^r+\eta^{-r}-2)\ne0,
\]
as \(\zeta^r=(\zeta^Q)^r=-1\) and \(\eta^r\ne1\). The other axis differences are likewise nonzero. Each occupied matrix position combined with the other binary axes costs \(p2^{t-2}\) roots by pairing opposite signs; coefficient 2 is nonzero in odd characteristic. Seven positions give exactly \(7M_0/4\).

For example \(\mathbb F_{419}\) and missing indices \(\{8,3,5,7\}\) give geometric minimum 3,352, but exact rational minimum 5,866. Sharing one hidden bit by replacing 3 with 6 still costs 5,866, whereas replacing it with 12 gives Shannon's middle value 5,028. The seven-cell witness changes no characteristic and does not invoke any claim about actual absolute shtukas.

## Exact finite replay for the 5,866-root witness

Work in \(\mathbb F_{419}[u]/(u^2-2)\), where 2 is a nonsquare. The element \(\omega=220+174u\) has order 840 (check its 840-th power and the powers \(840/q\) for \(q=2,3,5,7\)). Use axis denominators \(8,3,5,7\); the dyadic triple uses exponents \((1,3,0)\), the first odd triple \((1,2,0)\), and the remaining two axes use exponents \(0,1\) with coefficients \(1,-1\). Form each relative root from the product of the corresponding \(\omega^{840/q}\) powers. Relative Frobenius acts on these address lists by multiplication by 419, plus a shift of 1 on the last two axes (obtained by the common scalar in the construction). Direct reduction verifies 28 occupied addresses, row/column/other-axis line sums zero mod 419, invariant multiplicities, total mass 5,866 and relative fourth-power ghost \(245+320u\ne0\). The common scalar multiplies this last value by a nonzero fourth power.
