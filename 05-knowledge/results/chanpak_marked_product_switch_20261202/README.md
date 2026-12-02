# Subtracting a product of endpoint counts with one tournament arc

**PROVED.** For every positive even $d$, construct a strong marked tournament $C$ with exactly $d$ Hamiltonian paths starting at its marked vertex $t$. Give it any disjoint marked tournament $(B,b)$. There is a pair of tournaments on the same vertices, containing both inputs as induced subtournaments, for which reversing a single arc subtracts exactly
$$
                         S_t(C)\,S_b(B)=d\,S_b(B).
$$
Both boards are strong whenever the right factor is positive. The construction builds the left input in $O(\log d)$ vertices. The actual right input goes into the board with every orientation intact. Any two ordinary tournament heights differ by an even number, so an odd-times-odd subtraction cannot hold. [Construction, entry bijection and both absolute totals](PRODUCT.md) · [Executable construction](product_switch.py)

For example, a left mark with 60 starts and a right mark with two starts give one physical reversal on 20 vertices:
$$
 20,387,249\quad\longrightarrow\quad20,387,129=7\cdot2,912,447 .
$$
The first number and $2,912,447$ are prime. The two absolute totals were independently counted from the outgoing adjacency rows. This one switch therefore links the prime and septuple-of-a-prime forms needed by the [earlier Chan–Pak reduction](../chanpak_prime_atoms_paired_septuples_20261202/README.md). The observed gap is 120.

## Why the missing arc can be simulated in a difference

Across a missing forward arc of a digraph join, exactly $E_a(A)S_b(B)$ concatenations disappear. Reversing that arc creates return paths in a tournament. The [earlier one-defect boundary](../chanpak_binary_matrix_one_defect_boundary_20261202/README.md) and [one-backward-arc join identity](../single_cycle_floor_crevasses_lorentzian_joins_20261104.md) give the obstruction and its return count. The switch uses two small kernels with the same ordinary height and the same return count. Their terminal counts differ by two, so the return contribution cancels exactly across the edit. A second marked vertex in the left controller reads the factor of two as an actual endpoint count. The right input can only be entered from a designated gate, which multiplies the two independent marked counts. The [concurrent switch and endpoint inverse](../chanpak_endpoint_product_tournament_switch_20261202/README.md) give the same five-site core under reversed labels and independently program the right start count. Together the constructions spend any prescribed even product $ds$ on $O(\log d+\log s)$ vertices. [Explicit size and two control arcs](PRODUCT.md#programming-both-factors-and-activating-the-switch)

| Question | Result |
|---|---|
| How small is the switch itself? | Five vertices are necessary and sufficient for a marked one-arc kernel preserving the two positive join readings separately. A six-vertex kernel removes the forced factor of three in the lower ordinary height. [Minimality](ONE-ARC.md) · [Six-vertex kernel](PRODUCT.md#the-actual-subtraction-and-its-absolute-heights) |
| What happens for two arbitrary supplied marked inputs? | A square of two physical edits has mixed difference $4S_u(U)S_v(V)$ for every pair. A *single* edit gives the literal ordinary product under the left controller condition above. A one-arc formula retaining two unrestricted supplied inputs whenever their product is even remains open. [Four actual heights](ONE-ARC.md#two-independent-input-factors-in-one-strong-output) |
| Can the switch be iterated? | At a fixed root, $k$ five-vertex kernels give $2^k$ distinct strong heights. Each edit has an explicitly quantified loss independent of the other choices. [Transfer formula](ONE-ARC.md#what-is-retained-under-iteration) |
| Can local arithmetic be controlled without changing the midpoint? | For moduli $2^a3^b5^c7^d$ with $a\ge1$, one cube of actual strong tournaments with a common exact midpoint realizes every odd residue in each prescribed truncated 3-adic valuation class. The midpoint can vary with the class and the modulus. [Proof and finite generators](FIXED-CENTER.md) |

## The binary-matrix problem in one sentence

For $h\ge2$, the directed cycle on $h$ vertices has exactly $h$ Hamiltonian paths, one from each starting vertex. At $h=2$ use both opposite arcs and at $h=1$ use one vertex. Thus unrestricted binary square adjacency matrices realize every positive odd and even count. Isolated loops never affect the result.

There is also a logarithmic construction that keeps every unordered pair occupied. On a transitive spine of $m$ sites add an apex receiving an arc from everyone and sending arcs to a set $Q$. Each spanning path is an increasing prefix, the apex, and an increasing suffix. An empty suffix contributes one. For suffix minimum $j\in Q$, every one of the $m-j$ larger sites chooses its side independently. Hence $H=1+\sum_{j\in Q}2^{m-j}$. Reading $h-1$ in binary gives a witness on $1+\lceil\log_2 h\rceil$ vertices. This is the inherited [THM-5071, weighted digraph paths, part 4(a)](../../../01-canon/theorems/THM-5071-weighted-cycle-formula-for-digraph-path-totals-and-one-reciprocal-pair-exclusions.md). The order is sharp among digraphs that become acyclic after one vertex deletion. The same binary inverse, with each reciprocal pair resolved into a single direction, preserves its height exactly for $h=1$ and $h=1+2^j$ with $j\ge1$. A sparse oriented alternative uses $O(\log h)$ arcs and bounded degree. [Proofs and sharp resolution losses](DIGRAPHS.md)

For all realizations at fixed order, choosing the exact family of $h$ vertex permutations forces their consecutive arcs and gives a hitting-set condition on all other permutations. The tournament variant enforces one orientation per undecided pair. For example there are 120 loopless labelled $4\times4$ matrices at height seven and zero tournament matrices there. [Complete inverse and counting polynomial](MATRIX-FIBERS.md)

## Remaining Chan–Pak question

Chan and Pak ask whether every positive odd integer except 7 and 21 is an ordinary tournament height. The binary construction controls an absolute integer but makes use of reciprocal arcs. The tournament switch controls an absolute *difference* with no defective arcs, while its two endpoint heights still depend on the ordinary and return counts of the surrounding tournament. The unresolved step is choosing these simultaneous readings for each required prime or septuple. [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)

From this directory run the following exact checks. The Python scripts use the standard library. The last two commands independently count the 20-vertex example from the two supplied binary matrices.

```sh
python3 -B product_switch.py
python3 -B one_arc_check.py
python3 -B digraph_check.py
python3 -B matrix_fibers.py
python3 -B center_check.py
c++ -O3 -std=c++17 literal_check.cpp -o /tmp/chanpak-marked-product-count
python3 -B product_switch.py --prime-witness | /tmp/chanpak-marked-product-count
```
