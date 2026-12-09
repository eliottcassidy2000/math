# A real ternary unit window from the tournament cube

**Scope.** The fixed-spine four-tournament cube gives new exact three-count windows and a marked-port obstruction. They do **not** prove the [Chan–Pak spectrum conjecture](https://arxiv.org/abs/2308.10214) that every odd count except 7 and 21 occurs. This note also separates a literal three-rail square-path lift from the already proved all-size square-sum result. [Exact replay](chanpak_cube_ternary_windows_replay_20261209.js).

## 1. The same named root cannot be iterated with just one contact

Fix the spine \(0\to1\to2\to3\). Let \(a,b,c\) reverse \(02,13,03\), respectively, from the transitive orientation. This is the [three-cube of presentations](tournament_recursive_four_state_20261004.md) used in the [five-piece packing](tournament_cube_zeckendorf_ferrers_packing_20261209.md), not a cube of unlabeled tournaments.

For a port \(r\), put
\[
Q_r=\sum_{P_r}H(T\setminus P_r),
\]
summing over all nonempty directed paths starting at \(r\), with \(H(\varnothing)=1\). Append \(m\ge1\) transitive vertices and then a sink; let the final vertex beat \(r\), reversing just that one contact. Its count is \(H(T)+2^m Q_r\): by the [odd-cycle packing formula](https://arxiv.org/abs/2307.05569), a cycle using the lone reverse arc must close a rooted path with a parity-compatible subset of the \(m\) new ordinary vertices.

The exact cube table is:

| Mask | \(H(T)\) | \(Q_0,Q_1,Q_2,Q_3\) |
|---|---:|---|
| \(0\) | 1 | 8,4,2,1 |
| \(a\) | 3 | 6,6,6,3 |
| \(b\) | 3 | 12,3,3,3 |
| \(ab\) | 5 | 9,5,7,6 |
| \(c\) | 5 | 7,9,6,5 |
| \(ac\) | 5 | 5,7,9,6 |
| \(bc\) | 5 | 9,6,5,7 |
| \(abc\) | 5 | 6,5,7,9 |

There are six edges of the cube with unsigned gain two. **None** has the same \(Q_r\) at any common marked root. Thus this one-contact lift cannot keep a gain of two for all padding lengths on any of those edges. A cancellation of the cubic height contrast does not give a closed rooted transition.

## 2. Two contacts do give three consecutive odd counts

Use the [arbitrary-core two-contact rule](chanpak_backbone_20261115/ROOTED_CLOCK.md#an-arbitrary-core-two-contact-formula): append \(m\) transitive vertices, then \(b_*,v_*\), and reverse only \(b_*\to u\) and \(v_*\to r\) from the initially all-forward extension. Its count has form \(L2^m+M3^m+C\), where
\[
 L=2Q_r+Q_u,\quad M=2A_{ru},\quad C=H+B_{ru}-2C_{ru}.
\]
Here \(A\) counts ordered disjoint rooted paths times the count of the complement, \(B\) uses the same sum weighted by the two path parity signs, and \(C_{ru}\) reads odd paths from \(r\) to \(u\) times the complement. The cubic face symmetries do not remove the directional port label.

The finite check on all six gain-two cube edges and their twelve ordered pairs of distinct common roots finds **exactly two** matches of both exponential coefficients:
* \(0\to a\), \((r,u)=(0,2)\): \(18\,2^m+12\,3^m-3\) and \(18\,2^m+12\,3^m-1\).
* \(0\to b\), \((r,u)=(1,3)\): \(9\,2^m+4\,3^m-3\) and \(9\,2^m+4\,3^m-1\).

In the latter family, vertex 0 stays a global source. Delete it. On the upper sheet the remaining core is the triangle \(1\to2\to3\to1\); with \(r=1\), its contact \(u=3\) is the in-neighbor. Move the \(b_*\) contact to \(u=2\), the out-neighbor, by restoring \(3\to b_*\) and reversing \(2\to b_*\). The two exponential coefficients are unchanged and the constant increases by two. Before or after restoring source 0, this gives the three **physical** outputs
\[
\boxed{9\,2^m+4\,3^m-3,\quad9\,2^m+4\,3^m-1,\quad9\,2^m+4\,3^m+1}\qquad(m\ge1).
\]
The first window is \(27,29,31\). The older triangle calculation already gives the last two; the cube edge supplies the missing lower one and attaches all three to a common edit description. The three choices are *not* a claimed radix representation of arbitrary odd integers.

### A general limitation on uniform module gluing

Let \(P_j(T)\) be the number of ordered covers of a four-vertex tournament by \(j\) nonempty directed paths, whose vertices partition \(T\). Exactly
\[
(P_1,P_2,P_3,P_4)=(H,12+2H,36,24).
\]
For \(P_2\), the \(1+3\) and \(3+1\) splits contribute \(8+4c_3\); the \(2+2\) splits contribute 6, and \(H=1+2c_3\) on four sites. For \(P_3\) choose the one arc and place its block among the two other singletons, giving \(6\cdot6\).

Substitute this module for a vertex \(v\) of a fixed tournament \(S\), with uniform cross-module contacts. For \(j\) runs through the module, the context coefficient \(K_j\) counts compatible words in which every other vertex appears once and the \(v\)-symbol appears \(j\) times nonconsecutively. These words reconstruct actual paths by selecting an ordered cover, so the count becomes
\[
(K_1+2K_2)H+12K_2+36K_3+24K_4,\qquad K_1=H(S).
\]
If \(v\) is in a nonsingleton strongly connected component, a Hamiltonian cycle of that component can be opened at \(v\) into a two-run word, with the earlier/later components joined around it. Thus \(K_2\ge1\) and \(H(S)\ge3\). The smallest amplification of a two-count gain in this case is 10; it occurs on the directed-triangle context, with output \(5H+12\), i.e. \(17,27,37\). If \(v\) is a singleton component there is no return, and \(K_2=0\). A uniform substitution preserves a cube gain of exactly two only when \(S\) is transitive. Hence a useful induction needs nonuniform, marked contacts of the type above, not just a cubic module glued into an arbitrary context.

## 3. What a ternary square-sum construction could mean

Gerbicz's square-sum paths exist for every \(N\ge25\); the known construction carries extra endpoint/edge data and uses a radix-49 step, not a ternary theorem. See the [published proof development](https://github.com/o11k/numberphile-squre-sum-proof), whose readme describes the induction. The proposed new question can therefore be a **compatible ternary recursion**, not existence of an unmarked path beyond 25.

There is a literal smaller lift. If \(x_1,\ldots,x_n\) is a square-sum path, then \(9x_i\) is one rail. For each \(r=1,2,3,4\) the two sequences \(9x_i+(-1)^i r\) and \(9x_i-(-1)^i r\) are two other rails: alternating offsets cancel on each edge and the square root multiplies by 3. The neutral rail together with any chosen opposite pair is a three-path lift; all nine rails together partition the contiguous shifted window \([5,9n+4]\). The missing step is **eight compatible joins and the change of the boundary window**, not the edges inside the rails.

In fact a universal affine edge lift with offsets \(r,s\), from arbitrarily large input square labels \(k^2\) at every sufficiently large \(k\), would require \(Ak^2+r+s\) to be square. Successive square roots differ by a quantity tending to \(\sqrt A\); because these differences are integers, \(A\) is a square. Then the fixed-offset term must vanish, since the distance from \(A k^2\) to its neighboring squares grows without bound. Thus only opposite offsets are automatic; a ternary union of these rails is not automatically a single path. A proposed three-way continuation should name the bridge endpoints and prove their legal square contacts. Merely preserving square roots inside each rail cannot do that.

Mod 3 there is also the exact three-state residue screen: \(0\!-\!1\!-\!2\), with loops at 0 and 2 and no other edges. Allowed residues are an upper approximation of the integer graph, not a lift back. This is the correct sense in which a ternary observation exists without a ternary construction.

## 4. Ferrers, the “one-element” analogy, and the role of five

The [Zeckendorf–Ferrers cube](tournament_cube_zeckendorf_ferrers_packing_20261209.md) keeps five legal supports because adjacent Fibonacci slots cannot both be occupied. This is a useful **thin, support-only** comparison with [Tits/Lorscheid’s field-with-one-element viewpoint](https://arxiv.org/abs/2305.13809), not a field structure on tournaments. One precise implementation is to record legal monomials with zero relations \(x_i^2=0\) and \(x_ix_{i+1}=0\); a Boolean support read asks whether a configuration exists. The five legal masks do not form a matroid: \(\{\text{middle}\}\) cannot be augmented by either element of the larger legal set \(\{\text{ends}\}\). Nor does passing to Boolean support recover integer multiplicities: a sum of 3 path witnesses and a sum of 5 both become “present.” The missing port and multiplicity marks in Chan–Pak are exactly what the support read erases.

There are three distinct uses of “ternary” and “degree two”:

* Every connected degree-two Moore graph is an odd cycle: the diameter bound is \(1+2D\). The connected odd-sheet covers \(C_{km}\to C_m\) have smallest nontrivial odd sheet number 3. A fixed odd-modulus multiplication-table **row action** can give odd cycles (e.g. a unit multiplier of odd order); the full multiplication table is not a degree-two graph.
* Berggren's primitive-triple tree has three children plus a parent, so its nonroot undirected degree is four. Collatz's marked choices are different again: needing parity/valuation makes a guard, not a Moore property. A cubic Moore graph has three neighbors at a root but only two alternative forward neighbors after arrival.
* On \(p\) cyclic labels, compare the degree-two \(C_p\) with the disjoint-pair lift \(KG(p,2)\). At \(p=5\) this is Petersen: cubic, girth five, diameter two. For every larger odd prime, three pairwise disjoint duads make a triangle, destroying this Moore property. Thus five is exactly the odd-prime transition for this particular lift. Its edges have five omitted-label classes of three complementary pairings, rather than five forward moves. The rooted local simplex transition from triangle to tetrahedron is a genuine [geometric bridge](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md); Pollock’s additive budget five is still a separate assertion. Neither should be identified with Fermat’s exponent five.

A final finite hostile tests what “five cycles” actually retains. Petersen has twelve unoriented pentagons, each with a unique disjoint complementary pentagon (remove its five vertices: the remaining graph has five edges and no short cycle). So the *unoriented* pentagon-packing polynomial is \(1+12z+6z^2\), giving 49 at \(z=2\). The exact enumeration of all \(2^{15}\) orientations of Petersen yields at most **four** directed pentagons, and maximal pentagon-only weight \(1+2d+4e=13\), attained with \(d=4\) directed pentagons and \(e=1\) disjoint pair. Here 49 in the unoriented read is not Gerbicz's dilation proof. The oriented weight 13 is not itself a tournament path count: Petersen lacks edges, and other directed cycle lengths are excluded from this restricted statistic. The contrast quantifies how much is lost by carrying only the “5” label into the odd-cycle packing side of Chan–Pak.
