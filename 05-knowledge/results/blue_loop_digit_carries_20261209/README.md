# Even blue loops: digit carries, regular completion, and a recursive supply

Start from the [even/odd classification](../metagraph_even_odd_shell_terraces_20261209/README.md). Write \(k\) for the size of the folded clock; the board has \(2k\) vertices. A normalized terrace is a list \(r_0=0,\ldots,r_{k-1}\) of all residues, in which every nonzero unoriented difference occurs twice, except the even midpoint, which occurs once. The earlier return theorem identifies its signed lifts with marked cyclic transports of blue loops. A signed lift chooses each absolute step \(1,\ldots,k-1\) once. Write \(T(k)\) for normalized terraces and \(L(k)\) for physical blue loops. Never assume these transports are globally rigid.

## 1. The retained bit is a carry, not the entire signed word

Let \(h_i\) be the positive representative of \(r_i-r_{i-1}\pmod k\). Each corresponding step in \(\mathbb Z/2k\) is \(h_i\) or \(h_i-k\). For each class \(\{d,k-d\}\) with distinct members, the assignment of the two absolute labels is one independent bit. If the two \(h_i\)'s in the class agree, exactly one of the lifts is negative. If they are opposites modulo \(k\), either both or neither are negative. The even midpoint contributes one independently selectable negative bit. Therefore the terminal address is in the upper half precisely when
\[
 \left\lfloor\frac{\sum_i h_i}{k}\right\rfloor-N_{\rm same}-\eta\equiv1\pmod2,
\]
where \(N_{\rm same}\) counts equal-reading two-occurrence classes and \(\eta\) is the midpoint sign bit (zero for odd \(k\)). All the ordinary binary bits disappear from this reading. For even \(k\), the coarse endpoint also has fixed parity \(k/2\bmod2\), since the signed absolute steps sum to \(\sum_{d=1}^{k-1}d\bmod2\).

The central path arc, at address \(x_{k-1}\to x_{k-1}+k\), determines the diameter orientation on a semicircle. The original directed path closes into a cycle iff \(x_{k-1}\) is in the lower half: in that case address \(k\) beats address 0. This compares the central arc with the long chord without reconstructing any other arcs. An antipodal line has exactly one closable presentation, since the long chord is flipped.

Different lifts of a **fixed** coarse terrace are different boards. If two such lifts produced one board, their transports would differ by an automorphism commuting with reflection and acting trivially on the mirror pairs. This kernel lies in a binary flip group, while tournament automorphisms have odd order. Passing to the antipodal endpoint negates the terrace via inverse transport. To exclude coincidences of physical lines within one terrace, one also needs the diameter invariant proved in [ENDPOINTS.md](ENDPOINTS.md); merely distinguishing a terrace from its negative would not exclude a second transport for the same board.

## 2. The fixed triangle bucket is the global maximum

Let \(U\) be the result of reversing the named Hamilton path of a return board \(D\) (equivalently take the converse of its antipode). For the cyclic transport \(\tau:D\to U\), the degrees around \(\tau\) differ only at the output vertices 0 and \(2k-1\), by one unit in opposite directions. These vertices are antipodal, so half the vertices have degree \(b\) and half degree \(b+1\). Total degree forces \(b=k-1\); the path starts at degree \(k\) and ends at degree \(k-1\). The triangle formula \(c_3=\binom{2k}{3}-\sum_v\binom{d_v}{2}\) and discrete convexity now give the same maximal bucket for every even blue loop:
\[
 c_3(D)=k(k^2-1)/3.
\]
Thus not even *exact* triangle counts within that bucket distinguish the returning routes.

Add a marked vertex \(\ast\) that beats the high-degree half and loses to the low-degree half. This is the unique regular completion of \(D\). Insert \(\ast\) between the end and the start to close the named path. Reversing this marked spanning cycle is exactly: reverse the original path, then take its unique regular completion. The isomorphism extends by fixing \(\ast\), and the anti-reflection extends by fixing \(\ast\) as well. Conversely, delete \(\ast\) from any regular odd tournament with a marked spanning cycle, with the corresponding reversing reflection, and an isomorphism to the cycle-reversal fixing \(\ast\). The deletion is an even blue return with the original marking (the cut here is the marked vertex). This is an odd **cycle** return, not an odd path-metagraph loop. The extra point contributes \(k(k+1)/2\) directed triangles.

There is a second, independent binary compression. In the odd-cycle packing formula for the Hamilton-path count \(H\), a packing of \(a\) disjoint directed odd cycles has weight \(2^a\) (singletons complete it); count cycles up to cyclic rotation. A fixed-point-free anti-reflection cannot preserve a single directed odd cycle: its restriction would be a reflection with a fixed point. Thus \(H\equiv1\pmod4\). Modulo 8, two-cycle packings contribute only via fixed pairs of exchanged, **disjoint** cycles. If \(M\) counts pairs of exchanged cycles that **intersect**, it follows that
\[
 H\equiv1+4M\pmod8 .
\]
An intersection occurs exactly when a cycle includes both members of a mirror pair. This is a literal retained parity probe and an obstruction to using this carrier alone for the whole Chan–Pak spectrum.

## 3. Place a terrace inside every digit row, including repeated prime factors

Let \(a\) be odd, and \(b\ge2\). Take normalized terraces \(x\) modulo \(a\) and \(y\) modulo \(b\). Put row \(i\), column \(j\) at
\[
 y_j+b(c_jx_i+t_j\bmod a)\pmod{ab}.
\]
Traverse even rows forward and odd rows backward. Assume \(c_0=1,\ t_0=0,\ c_{b-1}=\pm1\) (residues modulo \(a\)), each \(c_j\) a unit, and \(c_{j+1}-c_j\) a unit. The alternating choice \(1,-1,1,-1,\ldots\) always works. The \(t_j\), \(j>0\), are arbitrary.

Each column exhausts its residue class mod \(b\). For every internal column jump, orient it by its column order even in reversed rows. The high digit of its difference is an affine bijection of \(x_i\), with slope \(c_{j+1}-c_j\). The actual low-digit carry adds a constant and does not change that bijection. Pairing with negatives gives precisely the coarse terrace multiplicities, including the self-negative midpoint when \(b\) is even. More formally if a coarse difference is not self-negative, each of its two coarse occurrences contributes one to every residue of that sign when taking forward and backward differences together; if self-negative, its one occurrence contributes two. Bridges come from a single endpoint column, have low digit zero, and see the \(x\)-differences up to sign. Thus the output is a terrace modulo \(ab\) even when \(\gcd(a,b)>1\).

The inputs are recoverable: the first row reads \(y\) and \(t\); column 0 reads \(x\); the row with \(x_i=1\) reads all \(c_j\). With fixed alternating coefficients this gives
\[
 T(ab)\ge a^{\,b-1}T(a)T(b).
\]
For a prime \(a=p\ge3\) the coefficient choices walk on the complete graph on \(p-1\) nonzero residues, starting at 1 and ending in \(\{1,-1\}\). Exactly
\[
 C_p(b)=\frac{2(p-2)^{b-1}+(p-3)(-1)^{b-1}}{p-1}
\]
such walks are available. Multiply the previous lower bound by \(C_p(b)\).

To turn this into a bound for physical loops, the automorphism subgroup centralizing the reflection embeds in permutations of the \(k\) mirror pairs (trivial binary kernel). By [Dixon's odd-order bound](https://doi.org/10.4153/CMB-1967-048-9) its size is at most \(3^{(k-1)/2}\). The signed-lift theorem consequently gives
\[
 L(k)\ \ge\ 2^{\lfloor k/2\rfloor-1}T(k)\,3^{-(k-1)/2}.
\]
In particular at \(k=5^r\) the row construction gives \(T(k)\ge12\,6^{r-1}15^{(k-1)/4-r}\), using \(T(5)=12\). Even with all allowed automorphism collisions, the lower bound for \(L(k)\) improves exponentially on the single-terrace binary family: the excess has exponential rate \(\log(5/3)/4\) per mirror pair. This is a supply theorem, not a closed form or a proof of global rigidity.

## 4. What carries across sessions

- The [square-sum 8–9 lift](../squaresum_ferrers_three_bit_port_lift_20261209/README.md) serpentinizes an actual path under reduction and retains a cut at 0. Here the zigzag builds the upstairs path, with the difference-cover condition certified by row permutations; at odd order a real new vertex repairs the cut.
- The [998001 digit-power selector](../decimal_998001_synchronized_basin_cones_20261209/README.md) uses separated decimal packets so carries cannot interfere. Here carries are **allowed** and absorbed as translations of a high-digit permutation. The closure carry is then kept only where it affects the final query.
- The [Fermat signed Gaussian bands](../fermat_dyadic_triangle_bands_petersen_spin_20261209/README.md) recover a valuation from a sign deck. Here a quotient terrace has a sign deck of its own, but closure is insensitive to all ordinary sign bits. The cutoff is whether the midpoint class exists, not a claim about later Fermat primes.
- The [20-aliquot base-9 reader](../aliquot20_base9_tournament_phase_decoder_20261209/README.md) distinguishes phase, edge report and node report. Likewise a coarse terrace, a signed transport, a labeled word and a physical loop count different things. The odd-order-group denominator quantifies just the transport-to-word loss.

The [endpoint note](ENDPOINTS.md) gives a sharper parity-only carry rule, a three-cut divisibility theorem, the exact small-order split, and the diameter invariant resolving the fixed-terrace line count.
