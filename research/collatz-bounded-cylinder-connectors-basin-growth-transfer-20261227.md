# Bounded Collatz connectors transfer basin growth exponents to every compatible cylinder

Use the ordinary shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x. A cylinder here is any nonempty intersection of a fixed arithmetic progression with a fixed finite admissible parity prefix (all congruences on positive integers).

**Uniform connector theorem.** Fix a cylinder C. There exist finite constants B,K and a finite family of affine maps such that for every sufficiently large integer y with 3∤y, a member maps y to x∈C with x≤B y and T^j(x)=y for some j≤K. The map from y to x, after making any definite choice of connector, has fibers of size at most K+1. In particular the quantitative conclusion is independent of whether y terminates.

For any set S of positive integers defined by an eventual-orbit property invariant under moving forward or taking a positive predecessor, write S(X)=#(S∩[1,X]) and S_C(X)=#(S∩C∩[1,X]). Then for constants depending on the cylinder,
```
S_C(B' X) ≥ (S(X)−O(log X))/(C' log(2+X)).
```
Thus the lower and upper power-growth exponents of any infinite such class agree with its global exponents on every compatible cylinder. In particular every fixed progression/prefix contains ≫_C X^0.84 terminating integers through X, for large X, using the slightly stronger numerical exponent in Krasikov–Lagarias's published proof. If any divergent orbit or nontrivial periodic basin exists, its class also occurs infinitely often in every cylinder. This neither asserts that such a class exists nor proves Collatz.

## 1. Reduce the fixed prefix to an odd modulus

If the parity prefix requires t steps with h0 odd bits, its affine map is (3^h0 x+C0)/2^t, and its legal starting inputs are one residue modulo 2^t. Extend the prefix if necessary to cover the entire 2-part of the fixed modulus, by the parity word forced on the given residue. On the resulting compatible input progression x=x0+2^t·3^a q z, gcd(q,6)=1, the prefix sends it bijectively to one progression of modulus 3^(h0+a)q, with a fixed affine inverse on that progression. Positivity holds for all sufficiently large inputs. Thus it suffices to connect any given large y to some z≡r mod 3^A q, with A≥0 and q coprime to 6.

## 2. A fixed-length bank of equal slopes

Take L=q−1 blocks (L=0 for q=1), each choosing parity word 10 or 01. Their maps are respectively (3z+1)/4 and (3z+2)/4. Their composite is
```
(3^L z + C)/4^L,    C_{i+1}=3 C_i + c_i 4^i, c_i∈{1,2}, C_0=0.
```
The possible C residues fill Z/q after L blocks. Indeed, the attainable set at each step is the union of two translates of 3 times the old set whose shift difference 4^i is a unit. If the set is proper, it cannot be invariant under a generator of the additive cyclic group, so its size increases by at least one. This elementary proof suffices independently of sharper block-length bounds.

Append h consecutive odd shortcuts in the forward direction, where h=1+v3(ord_q(2)); use ord_1(2)=1. Write p=ord_q(2). The combined word has total length 2L+h and endpoint W satisfying
```
2^(2L+h) W = 3^(L+h) z + 3^h C + (3^h−2^h)4^L.
```

## 3. Synchronize an arbitrary terminal seed, not only 1

Set W=2^e y, where y is ANY positive 3-coprime integer. Let H=L+h+A and P=2·3^(H−1). Define D=3^(L+h)r+3^h C+(3^h−2^h)4^L. To obtain z in the specified progression require
```
2^(2L+h+e) y ≡ D  (mod 3^H q).
```
Modulo 3^h this reduces to 2^e y≡−1, independently of the bank choices. Since 2 generates (Z/3^h)^×, there is a unique e0 modulo 2·3^(h−1) giving that congruence. First impose e≡e0 mod p on the q side and choose C from the complete q bank to satisfy the displayed equation modulo q. Then solve the full 3^H equation for e=e3 mod P; its right side after dividing by unit 2^(2L+h)y is a unit, since D≡−2^(2L+h) mod 3^h.

By the definition of h, gcd(p,P) divides 2·3^(h−1). The reduced 3^h condition implies e3≡e0 modulo that gcd. Thus the two exponent congruences are compatible by CRT. Choose e in a fixed positive interval of length lcm(p,P), with the lower endpoint large enough to guarantee z>0. All constants depend only on q,A, not y. For q=1 the q congruence is vacuous. This construction allows y to be divisible by primes dividing q: only division by 3 and units modulo 3^H is used for its terminal value.

The inverted z is a positive integer in the required progression. Its stipulated parity word is legal: the integral endpoint equation gives the unique starting residue modulo 2^(2L+h), since the multiplier 3^(L+h) is odd. Equivalently reduce its affine numerator modulo 2 and induct through each shortcut. The next e even steps from W reach y. Undo the original prescribed prefix from section 1. This proves a connector with bounded number of steps, bounded linear height cost, and only finitely many affine formulas. For a fixed x, the image y must be one of T^j(x), j≤K, so at most K+1 inputs can map to it. No finite computation is needed for the theorem.

## 4. Quantitative eventual-property transfer

The connector gives S_C(BX)≥(S_*(X)−O(1))/(K+1) for S_*={y∈S:3∤y}. To compare S_* with S, any 3-divisible x=2^k u (u odd, 3|u) maps in k+1 steps to y=(3u+1)/2, which is 3-coprime and ≤2X. Each such y has at most 1+floor(log2 X) original candidates (u is determined and k is bounded); the 3-coprime inputs themselves are included. Hence S_*(2X)≥S(X)/(2+floor(log2 X)). This proves the stated lower comparison (permitting the harmless bounded-exception subtraction). The opposite comparison S_C(X)≤S(X) is tautological. Constant rescaling of X and logarithmic factors preserve both limsup and liminf power exponents, using log(1+count)/log X if desired.

For the terminating class, use [Krasikov–Lagarias, Bounds for the 3x+1 Problem using Difference Inequalities, Theorem 6.1 and its proof](https://websites.umich.edu/lagarias/doc/krasikov.pdf). The paper's stated 0.84 exponent follows from its stronger feasible λ=1.7922310 (log₂λ≈0.84175): their Theorem 2.2 and §6 give a constant-factor power lower bound with that exponent. Thus our logarithmic cost still leaves ≫_C X^0.84. We have not rerun their computer-assisted linear program. If using just the printed 0.84 statement, the immediate bound is ≫_C X^0.84/log X.

The same reasoning holds for any basin of an eventual cycle and for the property of divergence, without assuming such seeds exist. Any nonempty eventual class contains arbitrarily large points by repeated even predecessors. Consequently if a counterexample exists, it has arbitrarily long compatible finite-prefix shadows in every nonempty progression; there is no nonempty modular cylinder of entirely terminating inputs unless all inputs terminate. Conversely the terminating class is dense in these cylinders. This is a topological and counting transfer, NOT a uniform density-one theorem or a new escape proof.

## 5. Exact replay and archive interface

Independent modular tests: 26,754 cases for all q≤41 coprime to 6, A=0,1,2, all residues r mod 3^A q, and arbitrary terminal inputs y∈{1,2,5,7,11,17,100}. For each q, dynamic programming built an integer C for each residue; exponent log mod 3^H was lifted one ternary digit at a time (at most three trials), and CRT checked by modular exponentiation. The maximum tested exponent was 2188093854238004391761, so not all instances were materialized as integers. For 1,015 cases with exponent ≤20,000 after positivity adjustment, exact integer inversion and every literal forward shortcut were independently replayed. All passed.

Old mechanisms: [session 327 shared phase and primorial returns](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session327_clock_orbits_and_activation_20261114/EXACT_PRIMORIAL_RETURN.md) and [session 328 independent phase clock](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session328_fermat_gluing_and_phase_repair_20261114/FERMAT_CLOCK_MEMORY.md). The transfer is the exact retention of a terminal seed and exponent congruence across the CRT interface. In contrast to the [short modular apex compiler](https://github.com/eliottcassidy2000/each-problem/commit/6cfb0ee784abbabe66a22b02f2d51a34943e005e), the connector preserves a physical orbit property and transfers growth rates; it pays a constant depending on the requested modulus and prefix, potentially enormous. Letting the cylinder width grow with X requires quantifying and improving this cost; it is not covered by the fixed-cylinder theorem.
