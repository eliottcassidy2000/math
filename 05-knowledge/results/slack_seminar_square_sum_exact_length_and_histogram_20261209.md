# Exact length and root histogram on the same square-sum paths

Join the [full square-root budget for exact lengths](slack_seminar_square_sum_exact_lengths_full_budget_20261209.md) with the [complete square-root residue histogram](slack_seminar_square_sum_short_linkage_length_residues_20261209.md). Merely combining two separate solutions would leave the length and residue counts on different paths. A scaled copy of the square-sum graph makes the two operations independent.

Fix an even root modulus M. For each of several disjoint endpoint pairs \((x_i,y_i)\), prescribe an exact edge length \(\ell_i\) and a full vector \(c_{i,r}\) of root counts modulo a positive integer \(d_i\), one for each residue r mod M. After deleting Z, there are mutually vertex-disjoint genuine square-sum paths meeting all these prescriptions if
\[
 \begin{split}
 &\ell_i\ge C_M d_i,\qquad |Z|+\sum_i\ell_i\le c_M\sqrt N,\\
 &\sum_{r\bmod M}c_{i,r}\equiv\ell_i\bmod d_i,\\
 &\sum_{r\ {\rm odd}}c_{i,r}\equiv x_i-y_i\bmod2\quad\text{whenever }d_i\text{ is even}.
 \end{split}
\]
Here \(C_M,c_M>0\) depend only on M. The last two conditions are necessary in any graph order. The theorem gives sufficiency in the stated size range. This is for the ordinary histogram; a signed or alternating histogram has different invariants.

## Create a zero-color channel, then keep it in reserve

The set \(\{M^2,2M^2,\ldots,\lfloor N/M^2\rfloor M^2\}\) contains a copy of the full square-sum graph on \(N'=\lfloor N/M^2\rfloor\): scaling a genuine edge multiplies its square root by M. All edges in the copy therefore have root residue 0. Choose two unused ports \(u_i,v_i\) in this copy for every pair (there are linearly many available and only \(O(\sqrt N)\) used terminals).

Outside the reserved zero-color trunks, make the short partial route from \(x_i\) to \(u_i\) through the histogram triangle gadgets, and a separate short connector from \(v_i\) to \(y_i\). Reserve \(d_i-1\) gadgets for each of the nonzero even additions, each nonreference odd paired addition, and the reference-odd double. The all-zero addition gadget is unnecessary. The constant robust diameter lets all these partial routes and gadgets be disjoint, avoiding every other port and terminal, at total cost \(O_M(\sum_i d_i)\) reserved vertices. Set the gadgets so every **nonzero** root count has its specified residue. The triangular congruence calculation is unchanged: since the two reserved ports are multiples of the even M, the parity of the total odd-root count in the two partial routes already equals \(x_i-y_i\bmod2\). That is exactly the compatibility for the reference odd class.

Let \(b_i\) be the actual total edge length of the partial route after these choices. It is \(O_M(d_i)\). Choose the stated \(C_M\) large enough that the remaining length \(\ell_i-b_i\) is at least the absolute minimum length for the full-budget exact-length theorem. In the scaled copy, delete Z and all reserved gadget/connector vertices that fall in the copy, apart from the ports. Those exclusions and all requested residual trunk lengths fit inside the scaled theorem's \(O(\sqrt{N'})\) budget by taking \(c_M\) small enough (M is fixed). Use that theorem to connect each \(u_i\) to \(v_i\) with exactly \(\ell_i-b_i\) zero-class edges, disjointly. Concatenate. This fixes the exact total lengths while changing no nonzero class counts. The total-count congruence then forces the zero class to be right as well.

The split into a marked switching region and a scaled zero-class trunk is exact. It uses a constant-size residue dictionary per unit of modulus, and does not require that any previously specified histogram occur on an arbitrary shortest path.
