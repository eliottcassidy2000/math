# Collatz: ordered many-arm first joins from rational parity loops

The [marked first-hit construction for \(110\)](https://github.com/eliottcassidy2000/math/commit/83eb57fa56233b3ff1243270908ef86c2ac00656) uses an integer negative fixed point of the three-step evolution. That integer is not necessary. **Every growing periodic parity word gives ordered families of pre-drop joins**, after rotating it to make its prefixes growing. In particular the construction works for a word having no integer cycle on either signed rail, and families can have arbitrarily many arms. This is an existence and exact addressing theorem, not an all-seed descent proof.

Use the shortcut map \(T_s(u)=u/2\) for even \(u\), \((3u+s)/2\) for odd \(u\), \(s=\pm1\). Let \(W\) be a finite word in 0,1 with length \(\ell\), number \(o\) of ones, and growth \(\alpha=3^o/2^\ell>1\). On the marked parity cylinder its affine map is
\[
 T_W(n)=(A n+b)/D,\qquad A=3^o,\quad D=2^\ell,\quad d=A-D.
\]
Here \(b\) is signed on the two rails. It is a unit modulo 3: the term contributed by the last odd step is a signed power of 2, while all earlier odd contributions have an additional factor of 3. The fixed point is the rational \(-b/d\), and the shifted coordinate \(d n+b\) multiplies by \(A/D\).

Rotate a growing word so that every nonempty prefix has coefficient \(>1\). Indeed give a step 1 the logarithmic weight \(\log(3/2)\) and a step 0 weight \(-\log2\); start after a lowest partial sum of the unrotated word. Wrapped partial sums gain the positive total. No nonempty prefix can have zero weight by coprimality of 2 and 3. The rotated word starts with an odd step and must now be regarded as the fixed marked block. For every sufficiently large integer block start, every nonempty prefix actually grows, because its additive constant is fixed.

## One arm and its exact address

Write \(\theta=\log_2\alpha\) and \(j_k=\lfloor k\theta\rfloor+1\). For a terminal integer \(m\), the path \(W^k0^{j_k}\) exists from a positive integer start with that exact endpoint iff, for all sufficiently large \(m\) in the indicated class,
\[
 d\,2^{j_k}m+b\equiv0\pmod{3^{ok}}.
\]
The start must be
\[
 n_k(m)=\frac{D^k(d\,2^{j_k}m+b)-bA^k}{dA^k}.
\]
To see this, invert the shifted-coordinate growth and undo the final halvings. The numerator is divisible by \(d\) since \(D\equiv A\pmod d\); the remaining divisibility is precisely the displayed congruence, since \(D\) and \(d\) are prime to 3. Formal \(W^k\)-evolution to the integer \(2^{j_k}m\) ensures the actual parity cylinder: a fixed parity word of \(k\ell\) shortcut steps has one residue class modulo \(2^{k\ell}\), and its formal final integral output condition describes the same class, because the numerator's leading coefficient is odd. The final zero steps are genuine since the output before them is \(2^{j_k}m\).

The ratio \(n_k(m)/m\) tends to \(2^{j_k}\alpha^{-k}\in(1,2)\). The block prefixes therefore stay above the initial seed, and all cooling steps except the last have height at least \(2m>n_k(m)\). The marked first strict drop is **exactly \(m\)**, not an earlier join or an earlier coefficient test.

## Arbitrarily many arms; their start heights can be ordered at will

For \(k<l\), the two congruences on the same \(m\) agree iff
\[
 j_l-j_k\equiv0\pmod{2\cdot3^{ok-1}}.
\]
Reduce the condition at \(l\) modulo \(3^{ok}\), eliminate the shared nonzero value \(-b/d\), and use the order of 2 modulo a power of 3. That order is \(2\cdot3^{ok-1}\), by lifting the valuation of \(4^u-1\). The periods nest as \(k\) grows.

For any fixed modulus \(P\) and any designated residue for \(j_l\bmod P\), the numbers \(\{l\theta\}\) in that residue subsequence are dense in \([0,1]\): the fractional parts of \(l\theta/P\) are dense because \(\theta\) is irrational, and specifying the floor modulo \(P\) selects one interval of length \(1/P\). It follows that each later \(l\) can be chosen arbitrarily large, with strictly larger \(j_l\) and with limiting seed ratio \(2^{1-\{l\theta\}}\) in any prescribed open interval in \((1,2)\). Inductively impose the congruence from the previous arm, which also imposes every earlier one by nesting. This gives any finite number of arms of arbitrarily long growth, with seed ratios in prescribed intervals, in any chosen relative order. Then choose the **same** sufficiently large \(m\) in the final single residue class modulo \(3^{o k_{\max}}\); all the earlier congruences are automatically satisfied. For example, choose disjoint intervals increasing with \(k\) so the largest seed has an arbitrarily large collection of strictly smaller rivals.

Let \(z\) be the trailing zero count of \(W\), possibly zero. Two arms with \(j_k<j_l\) meet for the first time at
\[
 2^{j_k+z}m.
\]
Indeed they share the final \(j_k+z\) zero steps, and the preceding parity is 1 on the short-cooling arm and 0 on the long-cooling arm. An earlier meeting would have equal remaining time to the common \(m\), since neither orbit hits \(m\) before its certified first strict drop. Determinism would then make all subsequent parities agree, contradicting that differing mark. The meeting height is above both starts, since \(j_k\ge1\) and both starts are below \(2m\). Thus the first joins form one ordered chain along the common descending tail, rather than an unmarked set of collisions.

## Not an integer cycle, even without an early triple

Take \(W=11011011010=(110)^3 10\). It has \(\ell=11,\ o=7,\ A=2187,\ D=2048\), and \(b=3767\) on the plus rail, so its rational fixed point is \(-3767/139\), not an integer. Its nonempty prefixes grow (including its final 10), and there is no 111 even across concatenated copies because the word ends in zero. The construction therefore gives any prescribed finite number of early joins before the first 111 on this rational example as well. It does not prove that a given seed falls on any of the constructed progressions. For each fixed family the terminal values lie in one usually very sparse arithmetic progression, not in every residue class.

Transfer: [Pell's marked clock join tree](https://github.com/eliottcassidy2000/math/blob/7241d43aad40a0f5bd478b2cb872adf07ddfec71/research/collatz-pell-shared-clock-join-tree-and-triangle.md) keeps the overlapping residue factors; in the present family the clocks nest, so one last mark genuinely suffices. [Gilbreath's first-exit transfer](https://github.com/eliottcassidy2000/math/blob/c10e8589cb8be655af2cc0679f57be30e3a779ab/research/gilbreath-integer-first-exit-transfer-fragmented-entrances.md) separates a later meeting from a certified crossing. The [dyadic/ternary Collatz comparison](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) likewise requires a common lift. The new freedom here is independent choice of the deterministic clock phase and the limiting start height without losing that lift.
