# The literal 15-of-16 Collatz gate and the injective obstruction

Use the shortcut map \(T(x)=x/2\) for even inputs and \((3x+1)/2\) for odd inputs. A stabilized dyadic address here means the least nonnegative representatives of its residues mod \(2^h\) eventually stop changing at a positive integer. Finite parity legality or unique columns does not by itself prove such stabilization, and eventual stabilization of the input is not a descent certificate.

## A seven-step gate with exactly one bad word

Require a seven-input parity word \(1\,w\,00\), where \(w\) varies over four bits. It has one plus the Hamming weight of \(w\) odd inputs. Seven is the unique duration of a packet of this fixed-first-odd, four-free-bit, rest-even kind with exactly one noncontracting coefficient, since \(3^4<2^7<3^5\). The free word \(1111\) gives slope \(243/128>1\); every other slope is at most \(81/128\).

Here is the physical test on the least positive representatives of the exact mod-128 classes (pairs are start, endpoint), in word order from 0000 through 1111:
\[
(85,2),(69,5),(13,1),(93,20),(113,8),(65,14),(89,19),(73,47),
(99,7),(51,11),(75,16),(59,38),(23,5),(7,5),(15,10),(95,182).
\]
On a lift of the row, the start increases by 128 and the endpoint by \(3^b\). Thus **all** realizers of each of the 15 good words drop within seven steps (in fact at the endpoint); every realization of the last word is strictly higher at the endpoint. The good endpoint ratios are all at most \(5/7\), the bad ratio at most \(182/95\). Consequently any concatenation of these compatible packets with at least twice as many good as bad has net descent, since \((5/7)^2(182/95)<1\). This is an actual sufficient budget rule, not a claim that all trajectories supply such a concatenation.

The bad map is \((243x+211)/128\), with unique fixed point \(-211/115\). Its legal repeated prefix of \(L\) packets is exactly \(115x+211\equiv0\bmod128^L\); the fixed point is in the base residue 95 and hence witnesses the compatible dyadic address. No positive ordinary integer can stay indefinitely on that one bad word. If repeated \(L\) times at a positive integer, the start is at least \((128^L-211)/115\). This is a solved per-address obstruction for the one constrained gate, not exclusion of all survivor words.

## The Ogg/torsion code labels the good gates, but labels do not force dynamics

In the [prior torsion–Ogg construction](https://github.com/eliottcassidy2000/math/commit/d85f065c7111c2745b677c009e62ec96e40f63e7), the four-bit code \((a_{11},a_{31},a_{41}\oplus e,a_{71}\oplus e)\), after flipping its first bit, identifies the 15 rational torsion types with the four-bit words missing \(1111\). Here \(a_p=[|T|\mid p+1]\) and \(e=[\dim_{\mathbb F_2}(T/2T)=1]\). Therefore the old code labels **actual full Collatz descent cylinders mod 128**, word for word. The odd, even cyclic, and noncyclic labels still refer to their group structure, not to the Collatz time or the orientation of a packet. The [Ogg supersingular theorem and its extensions](https://doi.org/10.3842/SIGMA.2019.007) are independent of Collatz; no implication from sporadic symmetry to a future good-bit choice is asserted.

## Once the fixed ports are allowed to move, even the bad sector is a perfect matching

Keep the first bit odd, but let the forced zeros occupy any two among positions \(1,\ldots,6\) (positions counted from 0). There are \(\binom62=15\) such choices, the duads of a six-set, a **second** 15. The all-one free word in each gate has five odd inputs. Their affine functions are \((243x+C)/128\); lexicographic order of the chosen zero-pair gives
\[
C=601,493,421,373,341,439,367,319,287,331,283,251,259,227,211.
\]
Compute these by \(A\gets3^b A,\ C\gets3^b C+b2^j\) at position \(j\) with bit \(b\), starting with \(A=1,C=0\). Their residues mod 243 are pairwise distinct: \(115,7,178,130,98,196,124,76,44,88,40,8,16,227,211\).

Consequently there is an exact matching of size \(15^L\) between the binary input addresses mod \(128^L\) and the ternary landing addresses mod \(243^L\), restricted to \(L\) all-bad packets in this moving-port family. The binary address determines the complete word by the Terras–Everett bijection. On the endpoint side the last packet is recovered from \(128y\bmod243\), and inverting \((243x+C)/128\) recovers the previous endpoint mod \(243^{L-1}\). Induct back through the packets. Every finite all-bad address has a positive representative, and all its packet endpoints grow. The input cylinders have dimension \(\log(15)/\log(128)\) in \(\mathbb Z_2\); the landing cylinders have dimension \(\log(15)/\log(243)\) in \(\mathbb Z_3\). The latter describes the set obtained by successively choosing the last packet and lifting its predecessor, not a claim that the endpoints of each forward trajectory converge in \(\mathbb Z_3\).

This is a rigorous limit to the proposed second-moment inference. On an individual nonrepeating orbit, distinct same-horizon starts indeed use distinct endpoint columns. But this entire exceptional symbolic family already has that property, with no collisions at **any** depth. Its incidence array is a partial permutation matrix (square after padding with empty rows or columns). A tournament adjacency matrix satisfies the much stronger \(A_{ij}+A_{ji}=1\) off the diagonal; the landing tensor does not. Imposing tournament anti-symmetry would insert nonexistent flow. The usable correspondence is the four free comparisons of a marked tournament cut, not a tournament edge law for the transport.

The moving-port result does not prove that any of its nonperiodic infinite branches stabilize to a positive integer. In particular every eventually periodic all-bad branch has a negative rational fixed point on its repeating tail: the composition has slope greater than one and positive offset, and the repeated tail selects its unique dyadic fixed address. Any earlier positive iterate would still be positive. The hard residual is the genuinely nonperiodic stabilizing branch. The [carry estimate for an individual survivor](https://github.com/eliottcassidy2000/math/blob/fc9ceb86e6cb730e99edf07eed8276cefabbce07/05-knowledge/results/collatz_tensor_endpoint_capacity_and_summable_carry_20261209.md) shows how little margin suffices, while this matching proves that mere uniqueness of columns cannot supply that margin.
