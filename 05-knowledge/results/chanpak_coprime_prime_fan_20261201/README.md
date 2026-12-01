# A three-leaf prime fan, and a coprime reflection quartet

A section of the Chan–Pak program can be studied in pairs and triples rather than projecting immediately to single path counts. We use the exact state \((h,g)=(f_T(1),f_T(2))\), where \(f_T(t)\) counts covers by \(t\) labelled optional directed path slots. A slot may be empty. In particular \(h=H(T)\) is odd, \(g\) is even and \(g\ge2h\) for nonempty \(T\). The ordered join \(A\to B\) multiplies the full slot polynomial: each slot is independently a path in \(A\) followed by a path in \(B\). “Primitive” below means \(\gcd(h,g)=1\), not merely that the single count \(h\) is prime.

This extends the [previous 3+1 probes](../chanpak_fifteen_probe_wheel_20261118/README.md) in a different direction: **three exits are on the same labelled tournament**, then the three outputs can be tested and reused as objects themselves. The cross-gcd requirement below complements the repo's [coprime matched switch](../chanpak_window_descent_20261115/COPRIME_SWITCH.md); it serves a different construction and does not replace the interface guards of that switch.

## 1. One fan formula for every mask

Place, from left to right, a singleton \(x\), a nonempty arbitrary tournament \(T\), and a transitive row of \(m\) singleton ports \(y_0,\dots,y_{m-1}\). All interblock arcs initially go forward. A mask \(M\) reverses exactly the arcs \(x y_i\) for \(i\in M\). Also write \(b=\sum_{i\in M}2^i\) for its integer mask. Then
\[
H(M)=a(M)h+b g,\qquad
a(M)=1-\sum_{\substack{j<i\\j,i\in M}}w(i-j),\qquad
w(d)=\begin{cases}2&d=1,\\2^{d-1}&d\ge2.\end{cases}
\tag{1}
\]
In particular \(H(\varnothing)=h\) and \(H(\{i\})=h+2^ig\). If the highest port is switched, the whole tournament is strong: any vertex can get to the highest port, then to \(x\), then through a core vertex to the other ports; vertices of the core are reached directly from \(x\). Otherwise, when at least one port is switched, the suffix after the last switched port is an ordinal singleton tail and may be stripped without changing \(H\).

**Proof.** Use the [Grinberg–Stanley odd-cycle packing formula](https://arxiv.org/abs/2307.05569). The original, entirely internal packs contribute \(h\). Every new cycle uses \(x\), returns from one switched \(y_i\), and has a forward middle in \(T\to y_0\to\cdots\to y_{i-1}\). Two such cycles cannot coexist in a pack. The subset visited in that middle must have odd size. For a nonempty middle \(U\),
\[
2\sum_{|S|\ {\rm odd}} H(U[S])H(U[\bar S])
=2\sum_{|S|\ {\rm even}} H(U[S])H(U[\bar S])=f_U(2).
\]
Indeed the sum of the two half-sums is the two-slot count by definition. In the signed difference, for every underlying odd-cycle pack the cycles and the remaining singletons are all odd-sized atoms; independently placing each atom on one of the two sides cancels the sign. For an empty middle the even expression equals 2 and the odd expression 0.

Thus each switched \(i\), with other switches temporarily ignored, adds \(2^i g\). The only overcount occurs when the forward middle starts at another switched port \(y_j\), \(j<i\): that starting arc is now reversed. In this case \(T\) is entirely outside the new cycle, the remaining intermediate singleton subset has even size, and the correction is \(h\) times the even expression for \(i-j-1\) singletons, exactly \(h w(i-j)\). These exclusions are disjoint by the first vertex after \(x\), proving (1).

## 2. A literal 3+1 rule for pairs or triples of counts

For every primitive state, there is some padding \(t\in\{0,1,2,3\}\) such that the three single-arc leaves at ports \(0,2,4\) give
\[
(h;\ h+U,\ h+4U,\ h+16U),\qquad U=2^t g,
\]
with all four entries pairwise coprime. The padding is an ordinal row of \(t\) singletons added before the ports, leaving \(h\) fixed and doubling \(g\) per singleton. The parameter \(t\) is chosen so that \(h+U\) is divisible by neither 3 nor 5.

Here is the exact arithmetic. Each leaf is coprime to \(h\). Any common odd prime between leaves divides respectively \(3\), \(12\), or \(15\) (take the difference and use primitivity to exclude divisors of \(U\)). Modulo 3, all three coefficients are 1; modulo 5 the only relevant comparison is coefficients 1 and 16, both 1. Among four choices of \(t\) at least two avoid divisibility by 3; among the four at most one is bad at 5. If one of \(h,g\) is zero at the prime, primitivity makes the condition automatic. The condition \(\gcd(h,g)=1\) is necessary for this form of pairwise coprimality.

For input cores \(T_i\), that condition reads
\[
\gcd\!\left(\prod_i h_i,\prod_i g_i\right)=1
\quad\Longleftrightarrow\quad
\gcd(h_i,g_j)=1\quad\hbox{for every ordered pair }(i,j).
\tag{2}
\]
It is stronger than pairwise coprimality of the \(h_i\). For example the four-vertex profile \((5,32)\) and five-vertex profile \((11,100)\) are individually primitive and their counts are distinct primes, yet their product state has common divisor 5. This is the information that a count-only composition loses.

### Prime examples and one exact return

Rows below are outgoing bit masks with zero-based vertices:
\[
\begin{array}{c|l|c}
&\text{board}&(f(1),f(2),f(3))\\\hline
A&(6,16,2,39,45,7)&(17,224,1449)\\
B&(48,17,51,23,32,10)&(19,256,1611)\\
C&(24,21,17,6,8)&(11,100,465)
\end{array}
\]
They satisfy (2). The ordered join of \(A,B\), with no padding, gives
\[
\boxed{17\cdot19=323}\quad\longrightarrow\quad57667,\quad229699,\quad917827 .
\]
The ordered join of all three, with \(t=3\), gives
\[
\boxed{11\cdot17\cdot19=3553}\quad\longrightarrow\quad45878753,\quad183504353,\quad734006753 .
\]
In both examples every leaf is prime (trial division in the replay), and each is a **separate one-arc flip from the same product center**. This is a finite primality result, not a claim that a generic fan gives prime values.

For a single flipped port \(j\in\{0,2,4\}\) after padding \(t\), the full polynomial of the leaf on the common five-port board is
\[
L_j(z)=z^{4-j}\left[z^{t+j+2} f(z)+
 z\big((z+1)^{t+j} f(z+1)-(z-1)^{t+j} f(z-1)\big)\right].
\tag{3}
\]
The cycle proof of (1) for one flip at general \(z\) uses \(f_S(-1)=(-1)^{|S|}H(S)\), or equivalently assigns each odd atom to either the added cycle or one of the \(z\) other slots. That yields the odd difference \(f(z+1)-f(z-1)\) for the middle, one power of \(z\) for the contracted cycle, and \(z^{4-j}\) for the forward suffix. A direct slot argument proves the ordinary join factors.

For the triple-prime example the leaf \(g\)'s are \(940779935744,\ 2113085066816,\ 4750771441184\). The full \(3\times3\) matrix \(\gcd(H_i,g_j)\) is all ones, so the leaves may feed back as a new triple. The replay uses that triple to perform **three further** exact primitive 3+1 steps, with paddings \(0,2,0\), ending with output sizes \(508,508,509\) decimal digits. It tests pairwise coprimality and all cross gcds at each step. No primality is claimed at those further steps, and no indefinite continuation theorem is implied.

There is also an all-strong example: take \(C\) joined with the order-six board \((2,44,17,53,3,21)\) of profile \((23,296)\). On seven ports, mask 116 has count \(3428793\); flipping one port gives masks \(117,118,84\) and three distinct primes \(3443719,\ 3480403,\ 2483617\). The common highest switch remains active in all four, hence all four boards are strong.

## 3. A different 3+1 object: a two-reflection quartet

The six-port masks \(7,13,15,43\) give the linear forms
\[
A=7g-5h,\quad B=13g-7h,\quad C=15g-13h,\quad D=43g-33h .
\]
Their six pairwise determinants are \(-16,16,16,64,128,-64\), in lexicographic pair order. Thus the gcd of **any pair** is exactly \(\gcd(h,g)\): the determinant kills the odd part of any common divisor of two forms after that gcd is divided out. A complete search in this particular fan verifies that no four such rows with nonzero power-of-two determinants exist with at most five ports, and these are the unique four with six. This classification is about the indicated coefficient criterion and fan only.

In fact the quartet has a simpler arithmetic description:
\[
(h,g)=\left(\frac{7B-13A}{16},\frac{5B-7A}{16}\right),\qquad
(A,B,C,D)=(A,B,4A-B,8A-B).
\]
Starting from the pair \((A,B)\), the new outputs are reflections of \(B\) about \(2A\) and \(4A\). This is not a one-flip tripod; the four outputs are specified states of the same fan. Since \(f(2)\equiv(-1)^{|T|}H(T)\bmod3\) by the parity of the exponents in the odd-cycle formula, any primitive \(T\) has \(h,g\) both units at 3. Exactly one of the four counts is divisible by 3: \(A\) for odd core order, \(B\) for even. It is composite because all counts are at least 9. So the arithmetic itself distinguishes a 3+1 pattern: three pairwise-coprime 3-unit exits and one forced multiple of 3. With the \((11,23)\) input above the four numbers are \(205935,383029,440711,1264451\), the last three all prime (and the first is divisible by 3).

## 4. What this changes for the inverse problem

Targeting \(N\) on a prescribed leaf becomes \(N=h+2^j g\) with a **realizable joint profile** \((h,g)\); on the reflected quartet it becomes a similar two-coordinate line. Equation (2) and the finite iterations explain why work on coprime pairs can do more than a count-level CRT argument: the actual physical slot counts survive and can be used again. The remaining issue for Chan–Pak is to meet these lines at **every prescribed** prime or sevenfold-prime target; producing many prime examples or having a coprime root does not prove that. A concrete next task is to bound the height gaps between attainable primitive \((h,g)\) on one fixed exit line while retaining the third read \(f(3)\) needed by (3).

Replay: [replay.py](replay.py) computes subset counts, slots, primality and the higher rounds. [direct.cpp](direct.cpp) independently enumerates Hamiltonian paths by subset DP on the actual labelled boards through 19 vertices, including the all-strong tripod, without the fan formula.
