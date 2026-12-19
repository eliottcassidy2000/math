# Erdős #367: a logarithmic gain for every even full-part threshold

For r≥2 even, let B_r(m) be the product of the full prime powers dividing m whose exponent is at least r. For each fixed k≥3 and even r≥2, there are infinitely many n for which

    product_{i=0}^{k−1} B_r(n+i) ≥ c_r n^(r/(r−1)) log n

with c_r>0. For k=2, the following also gives c_r n^(r/(r−1)) infinitely often without an epsilon loss. [Gupta’s Lean result](https://github.com/mnn31/erdos-367-palomar#erd%C5%91s-problem-367-exponents-for-products-of-r-full-parts) already gives the power exponent with epsilon loss. This note provides an unconditional uniform-in-r construction for the logarithmic refinement (constants may depend on r). No priority claim is made. It does not prove the main r=2 upper bound or address odd r.

## The two large adjacent full parts

Write r=2s and v=(x+1)/2. Use the majority polynomial

    P_r(x) = 2 sum_{i=s}^{r−1} binom(r−1,i) v^i(1−v)^(r−1−i) − 1.

For odd integral x its value is integral. As polynomials in v over the integers, P_r+1 is divisible by v^s and P_r−1 by (1−v)^s. Consequently [v(v−1)]^s divides P_r(x)^2−1 at integer x, because v and v−1 are coprime. Its derivative in x is

    (r−1) binom(r−2,s−1) [v(1−v)]^(s−1),

so it has degree r−1 and derivative a unit modulo every p>r at x≠±1 modulo p.

Choose an integer X>1, X≡1 mod 8. Put D=X²−1 and alpha=X+sqrt(D). Define x_j+y_j sqrt(D)=alpha^j. Let R be the product of the odd prime divisors of D. Whenever R divides j, every such prime divides y_j: the coefficient y_j is congruent to j X^(j−1) modulo any prime dividing D, by the binomial theorem. Furthermore D is divisible by 16. Thus (D y_j²/4)^s=[(x_j²−1)/4]^s is r-full: at 2 its exponent is at least 2s, at odd primes dividing D it is at least 3s, and the remaining exponents are multiples of r. It divides N_j−1, where N_j=P_r(x_j)^r, and N_j itself is an r-th power. The pair product is bounded below by a positive constant times N_j^(1+1/(r−1)), since (D y_j²/4)^s is comparable to x_j^r and N_j to x_j^[r(r−1)]. For just the pair one may use any such fixed X and j through positive multiples of R.

## Choose the orbit to give the third site a nonsingular lift

1. There is an odd prime p>r and x_* modulo p with P_r(x_*)^r+1=0. Indeed F(z)=P_r(2z−1)^r+1 is a nonconstant integer polynomial with F(0)=2. Choose huge positive z divisible by 4 and by every odd prime ≤r. Then F(z)≡2 mod 4 and is not divisible by those odd primes, but |F(z)|>2. An odd divisor gives p>r. In particular x_*≠±1 since at those endpoints the polynomial value P_r^r+1 is 2. Set Delta=x_*²−1 modulo p, a unit.
2. In the quadratic algebra over F_p with square root of Delta, let d be the order of x_*+sqrt(Delta). Norm one gives d dividing p−1 or p+1, according as the algebra splits or not. In particular p does not divide d. Define the integral polynomials T_d and U_(d−1) by (X+sqrt(X²−1))^d=T_d(X)+U_(d−1)(X)sqrt(X²−1). At x_*, T_d=1 and U_(d−1)=0 modulo p. Differentiating the difference of the two conjugate d-th powers gives U'_(d−1)(x_*)=d/Delta modulo p. Therefore among the p lifts of x_* modulo p² exactly one has U_(d−1)(X)=0 modulo p².
3. Choose X in a different lift class, impose X≡1 mod 8, and impose X≡0 modulo every odd prime divisor of d. These conditions are compatible by CRT and allow X>1. The last condition ensures gcd(d,R)=1; moreover p does not divide D. Choose j_0≡1 mod d and j_0≡0 mod R. For j=j_0+dR t we stay in the r-full pair class and x_j≡x_* modulo p.
4. In the fixed Pell algebra for this resulting D, alpha^(dR)≡1+p h sqrt(D) mod p² for h nonzero mod p. In fact the square-root coefficient of alpha^d has valuation exactly one by construction, and the scalar coefficient is 1 modulo p² by norm one and odd p. Raising to R preserves the nonzero lift slope since p does not divide R. Also y_j≡1 mod p on this phase, since alpha^j≡alpha mod p. Changing t by b p^(l−1) changes x_j by 2D h b p^l modulo p^(l+1). The derivative of P_r(x)^r+1 at x_* is nonzero modulo p (P_r(x_*) is a unit). Hence the standard digit induction uniquely lifts P_r(x_j)^r+1=0 modulo p to every p^l.
5. Use the least representatives t_l modulo p^(l−1). Then j_l=O_r(p^l) and log N_(j_l)=O_r(j_l). The indices do not stay bounded, since each N_j+1 is a fixed nonzero integer at a bounded index. For l≥r the r-full part of N_(j_l)+1 contains p^l, which is at least a constant times log N_(j_l). With n=N_(j_l)−1 this proves the stated triple result. Any longer window contains that triple.

The quadratic radicand can be nonsquare *without* being squarefree. This matters: X is chosen after p and d, and D=X²−1 is not fixed beforehand. Thus the proof does not require a non-Wieferich prime for any prescribed Pell unit. Its time phase and its local digit are independent CRT choices.

## Concrete checks and archive links

The preceding fixed-D experiment used X=17 and D=2 in the equivalent unit 17+12sqrt(2), and found lifts at every even threshold 4 through 32. For r=4, P_4(x)=(3x−x³)/2, and p=73 at index 1 gives the lift phase d=18 and first lifted t values 26, 1413, 315824. The variable-D recipe immediately passes beyond that range: at r=34 one can take p=61, x_*=19, d=62 and X=10633. Modulo p² the square-root coefficient of alpha^62 is 16p. Here D=113060688, its odd prime divisors are 3,13,409,443, and one permissible j_0 is 105994395. These are witness parameters, not inputs needed for the general proof.

The [exact signed Pell valuation graph](erdos367-935-pell-exact-valuation-signed-graph.md) keeps a shared index phase for several local targets; here we instead get freedom by choosing the orbit before choosing the index. The majority polynomial makes the flat endpoint orders a literal Pascal-binomial effect, not just an analogy to [Gilbreath carry layers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/figurate-zero-grid-gilbreath-pulse.md). Finally the [incoming-tree Wieferich boundary](collatz-unmarked-shortcut-graph-rigidity.md) supplies the contrasting mechanism: for a fixed clock, a stationary lift digit can obstruct reconstruction, whereas here one changes the clock to avoid exactly one digit.
