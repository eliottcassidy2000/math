# Electrical 7, 21, and 70; an exact p/7p rail and its lift obstruction

This starts from the actual [reflection-paired order-five metagraph](../metagraph_network_invariants_20261021/PROOF.md) and its [frozen incidence list](../merged_metagraph_black_quotient_bridges_20261020/census_n5.json), not an abstract replacement network. For the arithmetic target see [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## 1. Recover the exact electrical state, not just the two fractions

Ground node 0 in the order-five physical network G=B+2Q. Let L denote the reduced 9×9 Laplacian; use e0=0 for this chart. The integer Smith factors are six 1s, then 2,2,10274, with 10274=2·5137. Reloading the incidence data gives P=10274 L⁻¹ integral (verify by multiplying L P), and W=P mod 2 symmetric of rank three. Extend voltage vectors by a zero at node 0. The columns of W, written as ten-bit masks with bit i at vertex i, are exactly

    node   0    1    2    3    4   5    6   7    8   9
    mask   0  350  346  350  334   0  350   0  350   0.

For unit source 2 and sink 0, the column of P with its zero restored is

    (0,11327,12184,11467,11327,10274,11453,11394,11453,11262).

Dividing by 10274 recovers both stated fractions. Let E=coker(L mod 2) and V=ker(L mod 2); both have dimension three. There is a basis-free lift map β:V→E, given by y↦[L y_lift/2] mod 2. Changing the integral lift adds an image of L, so the map is well-defined. Every even Smith factor has valuation exactly one, hence β is an isomorphism (reduce a Smith decomposition). For this L its inverse is W: L P=10274 I shows β(Wd)=[5137 d]=[d]. Thus the **interior parity is the inverse of the mod-two defect handoff**, not a rounding artifact of resistance.

For any integral current d with ground implicit the parity of the scaled work is q(d)=dᵀWd. Because W is symmetric in characteristic two, q is linear. A terminal-pair resistance dᵀL⁻¹d loses its factor of two precisely when q=0. The full voltage loses it precisely when Wd=0. Therefore a nonzero element of ker q is an electrically hidden parity mode. Write a=We2, b=We4, c=We1, a basis. The work parity is zero on a,b and one on c. The hidden plane consists of a,b,a+b and zero. Node 1 reads (1,1,1) on this basis; in particular it detects a and b but misses a+b. Nodes 2 and 4 read (0,1,1) and (1,0,1) respectively. These three probes recover all of E; two binary probes cannot. Nodes 0,5,7,9 give zero. This also explains the exact finite tally over the 45 unordered single-source/sink pairs: 24 visible parity modes, 9 hidden modes, 12 with no two-primary mode. The two isolated non-self-converse sources 2 and 4 give the two generators of the hidden plane for this observer, not a new labeling of absent Hamiltonian totals.

## 2. A genuine 7/21/70 dictionary, and a no-go for a direct proof

There are **seven nonzero electrical parity states**. Pair a nonzero state x with a nonzero linear probe l that misses it, l(x)=0. Each x has exactly three such probes, giving **21 flags**. This is the Fano point-line incidence of the actual network; the resistance probe singles out one of its lines. It is an exact 7/21 structure, not an isomorphism of one missing count with a current value.

On the eight electrical states there are **70 balanced binary classifiers**, the four-element sides of partitions (with an output name fixed). Exactly 14 are affine linear tests (seven nonzero characters, either polarity); hence 56 are nonlinear. Equivalently a four-subset is an affine plane iff the XOR of its four elements is zero. Each of the seven nonzero XOR values has eight four-subsets, by linear symmetry. Output complement keeps the XOR. In each of the seven nonzero sectors there are four complementary pairs, with a canonical organization as a four-point translation torsor: translation acts freely since a nontrivial stabilizer would pair the four elements and give XOR zero. For a four-subset of XOR s≠0, S+s is the complement: otherwise one pair has difference s, forcing the other pair to have XOR zero. Thus quotienting by output complement gives seven affine tests and seven four-point sectors. Marking one pair in each sector leaves **seven marked and 21 unmarked pairs**; there is no preferred marking from the Fano data alone.

An electrical explanation using only the additive parity state cannot prove [the conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). The genuine operation of ordered joining with a directed triangle multiplies H by three. On the exponent-two group E, multiplication by three is the identity. Any encoding that is equivariant for those operations gives the same charge to 7,21,63. The first two heights are absent; the third is realized. In particular all 70 one-bit tests of this compressed state fail to separate them. One must retain an integer lift, not retrofit numerical labels onto the Fano plane. This rules out the proposed *direct parity-only* proof, not the use of a richer marked network.

## 3. A concrete integer lifting result: 31/217 and its exact dyadic continuation

Use [the one-apex accumulator](../tournament_computational_interfaces_fractran_20261127/README.md). A binary word gives incidences of an apex with a transitive spine, 1 for apex beats site, 0 for site beats apex. With integer address x and H=1 initially at x=0, appending 1 changes x↦2x+1 but keeps H, while appending 0 changes x↦2x and adds 2⌈x/2⌉ to H. This latter gain can be derived by counting the paths first using the new apex-to-last-site separator; it is the inherited exact word rule.

The prefixes 1010 and 1001100 have address x=10 and y=76, with H=9 and 63. Their shifted addresses X=x+1=11, Y=y+1=77 satisfy Y=7X. Append the same string of b ones and then a zero, b≥1. The ones do not change H; the zero contributes 11·2^b and 77·2^b. The pair is exactly

    p_b=9+11·2^b,     7p_b=63+77·2^b.

Both tournaments are strong, since the active words start with 1 and end with 0. First examples: 31/217, 53/371, 97/679. The construction does not assert primality for arbitrary b, much less infinitely many primes. The inverse for this rail is literal: check whether (p−9)/11 is a positive power of two with exponent at least one. Modulo 70, the second rail cycles 7,21,49,35 as b varies mod 4. In the first two residue classes it exhibits actual integer witnesses with the two forbidden shadows; neither forbidden integer is hit. The p lane hits units ending in 1,3,7 but never 9. (The last claim is about this family, not all admissible p.) This quantifies exactly what is and is not gained by the 70-wheel.

The same-suffix limitation is exact. Put δ=Y−7X and ε=H_y−7H_x. Appending a common 1 sends δ↦2δ with no change to ε. Appending a common 0 sends δ↦2δ+6 and adds δ+6·[X odd] to ε; the two shifted addresses always have the same parity since δ is even. Starting with aligned ε=δ=0, a first 0 can preserve ε only if X is even at that step. It creates positive δ. A second 0 necessarily increases ε, and no later common suffix decreases it. Thus **at most one zero** can be used in the shared-tail read if it is to retain the exact 7 ratio.

This also obstructs a broader uniform fixed-block repair: allow two different suffixes, but demand that they preserve both the shifted-address ratio and the count ratio for infinitely many initial addresses already satisfying both ratios. For a fixed length t, the new shifted address is 2^t X−d, where d is the binary word indicating the zero positions. The leading coefficient in the added count, as a function of X on each parity, is rev_t(d). The shifted-address equality for infinitely many inputs first forces equal lengths and then d_y=7d_x. The count equality forces rev_t(d_y)=rev_t(d_x). Both imply d_x=d_y=0. This does not exclude adaptive different words depending on the target, or preserving the exact count ratio without restoring the address ratio.

## 4. What to try next

The restored address and exact count are two genuinely different interfaces, just as terminal work and interior voltage are. The useful next lemma is an **adaptive address reset**: restore the address mismatch after the first shared zero by separate corrections on the two boards, while maintaining the count ratio and permitting another target-dependent zero. A successful rule would extend the sparse rail into an actual selector. It is a sharper target than searching for a new parity code, since the exponent-two no-go and the fixed-block obstruction already exclude those shortcuts.
