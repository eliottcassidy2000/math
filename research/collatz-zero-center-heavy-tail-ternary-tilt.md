# Uniform rational zero-center offsets: heavy tail changes the ternary residue law

Companion to the [zero-center converse/Pascal tree](https://github.com/eliottcassidy2000/math/commit/8d08938c7bf2b979f84f657b18685a965b52c5a1) and [small-offset gap law](https://github.com/eliottcassidy2000/math/commit/cfc0e8346d067c0e8a9c18e9045447c5133a88e2). **Proved using Goldie's renewal theorem.** This couples the real and 3-adic evaluations of the same random bits, and is not a probability model for actual positive Collatz orbits.

## Exact census model

Choose uniformly from the 2^(t−1) distinct rational centers of first-hit depth t. With forward affine map (3^h x+C)/2^t, the center is −C/3^h and forward last bit is 1. Read the word backward, then the remaining bits are independent fair B_i. The carry expansion gives
    X_t=C/2^t = 1/2+(3/2) Z_(t−1),
    Z_n=sum_(i=1)^n B_i 3^(B_1+...+B_(i−1))/2^i.
Here equality is in law (or under the reverse word correspondence). E Z_n=n/4 and E X_t=(3t+1)/8. Yet the real limit Z is finite almost surely because E log(3^B/2)=(log3)/2−log2<0. Grouping the ones with geometric interarrival gaps G_i gives
    Z=sum_(j>=1) 3^(j−1) 2^(-G_1−...−G_j),
which is exactly [Tao's 3-adic Syracuse series](https://terrytao.wordpress.com/2020/01/25/equidistribution-of-syracuse-random-variables-and-density-of-collatz-preimages/) before the initial forced affine step. The real and 3-adic series are evaluated on the SAME sequence of gaps.

## Tail and tilted word law

Let A=3^B/2, D=B/2. Then Z=D+A Z' with Z' an independent copy. Conditions of [Goldie, Implicit Renewal Theory and Tails of Solutions of Random Equations](https://doi.org/10.1214/aoap/1177005985) hold: EA=1, positive E(A log A)=mu=(3/4)log3−log2, nonarithmetic log A because log3/log2 irrational, bounded coefficients, no deterministic affine common fixed point. The exponent is 1 and the renewal numerator is E[(D+AZ')−AZ']=E D=1/4. Thus
    u Pr(Z>u) → 1/(4mu),
    u Pr(X>u) → 3/(8mu), X=1/2+(3/2) Z.

Given a fixed unforced word w of length l, the remaining Z is a fixed affine image of an independent copy, with multiplier a_w=prod A_i. Tail asymptotics therefore give
    Pr(w | X>u) → 2^(-l) a_w.
This is the independent tilted bit law with Pr(1)=3/4, Pr(0)=1/4. Any prescribed ternary precision 3^m is settled after m ones, including the initial forced one; truncate at a fixed long prefix and then let that length tend to infinity under the tilted law. Hence all finite ternary residue laws under real extreme conditioning are exactly those of the same Syracuse series using geometric gaps with success 3/4, followed by the forced affine step. The unconditional bit law is fair.

In particular X mod9 is 8 with conditional limiting probability 4/5 versus unconditional 2/3: the next gap is odd with probability 1/(2−p), and odd gives 8. The other limiting residue is 2. The finite word with no second one has residue 5.

## Exact deeper check: mod 27 and total variation

For a gap success probability p, set q=1−p. The law of G_1 mod6 on r=1,...,6 is p q^(r−1)/(1−q^6), and G_2 is odd with probability 1/(1+q). Mod9,
    Z=2^(-G_1) (1+3·2^(-G_2)),
with bracket 7 for odd G_2 and 4 otherwise. Then X mod27=14+15 Z mod27. Exact rational arithmetic gives, in residue order (2,8,11,17,20,26):
    fair probabilities   (8,4,2,16,11,22)/63,
    tilted probabilities (64,16,4,256,205,820)/1365.
The TV between the limiting unconditional and conditional mod27 laws is exactly 206/819 (about .251526), versus 2/15 at mod9. In particular residue 26 grows from 22/63 to 164/273. This gives a named next test beyond a scalar real-offset tail.

## Finite-depth survival of the tilt

Let x_t→∞ and limsup log x_t/t<mu. Couple Z_n with Z via
    Z−Z_n=(prod_(i<=n)A_i) Z' .
For 0<s<1, E Z^s is finite (subadditivity of powers and EA^s<1); hence E(Z−Z_n)^s=(EA^s)^n E Z^s. Markov at epsilon x_t and multiplication by x_t gives a negligible bound when s is sufficiently close to 1, since log E A^s=mu(s−1)+O((s−1)^2). Squeeze the two tails and then let epsilon→0. The same argument after fixing any prefix proves the finite-board conditional word law, and by truncating at a long fixed prefix the finite ternary residue laws. Thus x_t Pr(X_t>x_t)→3/(8mu) and the full finite-resolution bias hold in this strict regime.

If liminf log x_t/t>mu, take s>1 close to 1 and use Minkowski to get E Z_n^s <= C_s (EA^s)^n. Then x_t Pr(X_t>x_t)→0. The critical window at equality is not claimed here. Conditioning on total odd count is also a different, open test.

The [stationary solenoid overlap](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-stationary-grid-half-log-deficit-via-solenoid-overlap.md) prices the two-place evaluation on a common code rather than independent samples. The [ternary circulation entropy theorem](https://github.com/eliottcassidy2000/math/commit/d2ef0cd9954d11c0c609c34001f3b5cc8b629a68) uses a different deterministic empirical cyclic law, not this tilted center distribution. The large-offset result gives no positive-trajectory descent or fixed-composition theorem.
