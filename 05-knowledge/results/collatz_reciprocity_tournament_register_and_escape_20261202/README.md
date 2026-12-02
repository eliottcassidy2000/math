# Reciprocity reads the next parity bit; finite slots do not control escape

This extends [the exact Fermat phase marker](../growing_triangle_and_exact_fermat_phase_marker_20261202/README.md), [the balanced cyclic register](../cyclic_triangle_dyadic_parity_register_20261202/README.md), [the signed multiplication-table probes](../fermat_signed_collatz_triangle_probe_20261202/TABLES.md), and [the operator slot-splitting audit](../isp_slot_splitting_and_planar_jacobian_boundary_20261202/README.md).

## 1. The two supplementary characters are exactly two parity bits

Let \(T_-(x)=x/2\) for even \(x\) and \(T_-(x)=(3x-1)/2\) for odd \(x\). With odd address \(N=2x+1\), the supplementary [quadratic character laws](https://crypto.stanford.edu/pbc/notes/numbertheory/quadrecip.html) give a literal pair of bits:
\[
 (-1)^x=\left(\frac{-1}{N}\right),\qquad
 (-1)^{T_-(x)}=\left(\frac{2}{N}\right).
\]
The second equality follows from the four residues \(x=0,1,2,3\bmod4\), giving signs \(+,-,-,+\). For \(T_+\) the second character is \((-2/N)\), since the sign flips exactly on the odd branch. These are Jacobi symbols; primality of \(N\) is unnecessary. Iterating the address update for the minus sign gives \(N'=(N+1)/2\) on the even branch and \(N'=3(N-1)/2=3x\) on the odd branch. Thus \((2/N')\) is the next readout, but not an extra readout of the same unupdated fixed residue. In particular a prime odd address beyond 3 cannot stay prime across such an odd edge. If one strips the forced factor 3, both supplementary signs flip because \((2/3)=(-1/3)=-1\).

The distinction between quadratic information and deep parity is exact. For the \(i\)-th bit \(b_i(x)=T_-^i(x)\bmod2\), adding \(2^i\) to the input preserves all previous bits but flips \(b_i\): the \(i\)-step difference on the shared prefix is \(3^c\), where \(c\) is its odd count. The sign \((-1)^{b_i}\) therefore lives entirely on odd Fourier frequencies of \(\mathbb Z/2^{i+1}\) and has zero conditional mean on each fixed earlier residue class. This is the dyadic shell just above the earlier bits, not a statistical independence assertion about any one integer orbit. No combination of the two fixed supplementary signs predicts it for \(i\ge2\). Adding finitely many ordinary congruences on the original address modulo odd integers cannot supply it, by CRT. Reflection interchanges the plus/minus versions; see [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf) for the parity conjugacy.

## 2. Reciprocity supplies tournaments but does not constrain which finite words they carry

If \(p_i=2x_i+1\) are distinct primes \(3\bmod4\), orient \(i\to j\) when \((p_i/p_j)=+1\). Reciprocity guarantees exactly one orientation. Given **any** finite labelled tournament and **any** finite parity word beginning 1 at each vertex, the two requests can be realized simultaneously by such primes. The parity word fixes \(x_i\bmod2^{k_i}\) and hence \(p_i\bmod2^{k_i+1}\). Choose the primes sequentially: at each earlier prime choose a nonzero square or nonsquare to give the requested Legendre sign, and combine these choices with the dyadic residue by CRT. [Dirichlet's theorem](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf) supplies arbitrarily large primes in that reduced class. Reciprocity supplies the reverse signs. More generally words with first bit 0 can also be attached, but the appropriate exchange law is the signed pair \((p_i/p_j)(p_j/p_i)=(-1)^{b_0(x_i)b_0(x_j)}\), not a tournament edge on those other pairs.

For example \(p=(179,631,1423,4091)\) gives edges \(01,02,12,13,23,30\) and the respective shortcut words \(111011,100010,101101,110001\) on \(x=(89,315,711,2045)\). The arbitrary finite prime labels are different starts; they are not asserted to be consecutive points on one orbit. Since every tournament occurs even in a prescribed long all-odd cylinder, the finite reciprocity shape alone cannot rule out worst-case growth.

## 3. An unlabelled tournament can carry the full word near the information limit

A concrete register does not need to leave vertex labels external. For \(n\ge64\) payload vertices, take \(q=\lceil\sqrt n\rceil\), and add \(2q\) anchors indexed by a coordinate (0 or 1) and a digit mod \(q\). Number payload positions by \(t=iq+b<n\) and give them pair \((b,b+i\bmod q)\). The pair is injective. Direct each anchor to exactly the payloads matching its coordinate/digit, and order the anchors transitively. Reserve the payload cyclic band \(t\to t+s\bmod n\) for \(1\le s\le L=3q+1\). This does not double-assign an edge because \(2L<n\).

Each anchor beats at most \(q\) payloads and at most \(2q-1\) anchors, so its outdegree is below \(L\), while each payload has at least \(L\) wins. Thus the anchor set is intrinsic, its order is canonical, and each payload address can be read from its two anchor losses. The other
\[
C=\binom n2-nL
\]
payload contacts are free independent bits, decoded without labels. The entire tournament is strong: the payload band contains a directed Hamiltonian cycle, and every anchor has both an incoming and an outgoing contact with it. Hence \(k\) arbitrary parity bits fit on \(\sqrt{2k}+O(k^{1/4})\) vertices, asymptotically optimal even for arbitrary unlabelled registers by the \(2^{\binom N2}\) bound. With a fixed depth, writing one bit changes at most one free arc. One may reserve \(\lceil\log_2(C+1)\rceil\) cells for a Gray-coded fill length and use ordered joins of growing strong blocks if an append-only variable-depth history is wanted. This is a register, not a claim that a Collatz step deletes or rewires vertices in that register automatically.

A single Hamiltonian-path count is a substantially weaker register: on \(N\) vertices it has at most \(N!\) possible values, so storing every \(k\)-word in that scalar alone requires \(k\le\log_2(N!)\). Thus the full orientation can retain \(\Theta(N^2)\) bits while the scalar can retain at most \(O(N\log N)\). This matters when proposing a Chan–Pak height as a Collatz state.

## 4. Independent polynomial action with a controlled limit, and the remaining collision

On \(\ell^2(\mathbb N_{>0})\), let \(D_i e_x=(-1)^{b_i(x)}e_x\). The product
\[
P_w=\prod_{i<k}\frac{I+(-1)^{w_i}D_i}{2}
\]
is the exact orthogonal projection to the positive integers with parity prefix \(w\). This is a character selector like the paper's Split device, but here the coordinate observables are diagonal and exact. It can also be controlled with **one** bounded operator: give \(e_x\) diagonal value \(\theta(x)=\sum_{i\ge0}b_i(x)3^{-i-1}\). Depth-\(k\) cylinders lie in disjoint closed intervals separated by gaps at least \(3^{-k}/2\). Assign an independent scalar of modulus at most 1 to each interval. Piecewise-linear interpolation through the gaps, followed by Bernstein approximation, gives a polynomial of the one diagonal operator, uniformly within \(\epsilon\) of the desired action, of degree \(O(9^k/\epsilon^2)\); its operator norm is at most 1 because the Bernstein weights are convex. This makes concrete the price of independent slot selection as the scale increases.

Small errors at each finite depth do not settle the limit. Here is a concrete permanently rising finite-word stress test. Use successive prefixes of \(1110\,1110\,1110\ldots\) for \(T_-\). One return is \(x\mapsto(27x-19)/16\). For \(x\ge2\), every return strictly grows, and the three intermediate odd steps grow as well, so every positive lift of any displayed complete prefix has no descent during that prefix. Nevertheless the unique infinite address is \(19/11\) in \(\mathbb Z_2\), not a positive integer. The first few least nonnegative representatives of the classes mod \(16^m\) are \(9,25,3353,23833,285977\); in general
\[
r_m=(19+d_m16^m)/11,\quad d_m\equiv-19\cdot16^{-m}\pmod{11},\quad 1\le d_m\le10.
\]
Their nested cylinder projections are norm one at every finite depth but tend strongly to zero on the actual positive integers, because no integer is in their intersection. This is an exact example of evidence escaping to larger integer addresses, rather than surviving the limit.

**The proof target left over:** not another unrestricted parity code, but a mechanism relating the size of the least positive address to the admissible growth word. For the minus map, all-odd growth near 1 has sharp length \(v_2(x-1)\), saturated by \(x=1+2^k\). More complicated words require an inequality linking the \(\bmod 2^k\) address, the product \(3^{\#1}/2^k\), and the accumulated affine term. The relevant distinction from the attached operator proof is where the compactness lies: that proof keeps fixed witness vectors and a uniform positive margin, whereas in a failed Collatz limit argument the witnesses may drift to new integers at every depth. No Collatz conjecture is claimed here.


## 5. The exact address update, rather than an added bit with no arithmetic guard

Given an infinite requested word, let \(r_k\in[0,2^k)\) be its least residue at depth \(k\), \(u_k=T_-^k(r_k)\), and \(o_k\) its number of odd steps so far, using \(T_-(0)=0\). For requested next bit \(w_k\), the next carry is \(\delta_k=(w_k-u_k)\bmod2\). Then
\[
r_{k+1}=r_k+2^k\delta_k,\qquad
u_{k+1}=\big[3^{w_k}(u_k+3^{o_k}\delta_k)-w_k\big]/2.
\]
This is an exact state update on nonnegative representatives, not a heuristic parity process. The requested word belongs to a nonnegative integer iff these digits \(\delta_k\) are eventually zero, because \(r_k\) is the ordinary base-two truncation of the inverse parity address. For the plus version change the minus sign in the final numerator to plus. To test descent on an entire finite cylinder, write \(2^k T_-^k(x)=3^{o_k}x-C(w)\), where \(C(w)>0\) whenever there is an odd step. If the multiplicative slope is less than one, all positive lifts descend at that endpoint. If it is greater than one, endpoint descent is exactly \(x<C(w)/(3^{o_k}-2^k)\). With the plus sign the inequality instead requires a multiplicatively contracting word and \(x>C(w)/(2^k-3^{o_k})\). This locates the unresolved synthesis precisely: a proof must bound the least address of growth words relative to such a real-height threshold, not merely check that each parity extension exists.
