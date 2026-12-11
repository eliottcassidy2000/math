# Exact independence in the joint Singer census: a Pell–Fermat ladder

2026-12-11. Take [Gauss's joint Singer formula](gauss_singer_joint_image_two_cycle_k3_cm_20261211.md) as input. For an odd prime power q=p^e, the two marked events (rational two-cycle and large image) are independent exactly in these two cases:

1. p is inert in Q(sqrt(-2)) and e is odd.
2. q is a prime-power term of the ladder Q_0=17, Q_(i+1)=2 Q_i^2-1.

The second case is exceptional among split primes: the candidates are pairwise coprime, grow doubly exponentially, and every prime divisor of Q_i is 1 modulo 2^(i+4). The first three terms 17, 577, 665857 are prime by trial division. The fourth is composite, by the exact factorization below. This is a classification of independence, not a primality prediction for the later terms or a statement about integer Sidon deletion.

## Frobenius becomes a signed Pell defect

Write a_q for the trace on E: y²=(x-1)(x²-1/2), and put chi=chi_q(-2). The two marginal sizes are q(q+1)/2 in a population q², so the joint count minus the independent count is exactly

    4D = chi*(a_q²-q-1) - (q+1).

The following supplies the small CM calculation explicitly. Translation gives y²=X³+2X²+X/2. The quotient by (0,0) is y²=X³-4X²+2X, as in the degree-two isogeny y²=x³+a x²+b x -> y²=x³-2a x²+(a²-4b)x. Explicitly the map on the open x≠0 is (x+a+b/x, y(1-b/x²)), so it preserves the invariant differential. The quotient is the quadratic twist by -2. Composing the isogeny with the inverse twist isomorphism over Q(sqrt(-2)) gives an endomorphism alpha with differential sqrt(-2) up to sign. In characteristic zero this proves alpha²=[-2] (a nonzero elliptic endomorphism is separable). Everything has good reduction at odd p: on the translated model b=1/2 and a²-4b=2 are odd-prime units.

If p is inert, the isogeny to the nonsquare twist forces a_p=0. The Frobenius polynomial x²+p now gives a_q=0 for odd e and a_q²=4q for even e. Hence D=0 in odd degree and D=(q-1)/2 in even degree.

If p splits, the reduced alpha is defined over F_p, so it commutes with Frobenius. On a rational Tate module at an auxiliary odd prime different from p, alpha has trace zero and eigenvalues ±sqrt(-2), so its centralizer is the two-dimensional span of 1 and alpha. Frobenius of F_q is A+B alpha with A and B rational: its traces against 1 and alpha are 2A and -4B, both integral because these are elliptic endomorphisms. Its trace and determinant make A+B sqrt(-2) an algebraic integer, hence A,B integers (this quadratic ring is maximal). The determinant is q, so

    q=A²+2B²,      a_q=2A,      2D=A²-2B²-1.

Thus even the direction of the split dependence is read by one indefinite quadratic form. Independence means A²-2B²=1; the positive Pell units are (3+2 sqrt(2))^j with j≥1 (j=0 gives q=1). Put u=3+2 sqrt(2). The field size is

    q = 2A²-1 = P_j := (u^(2j)+u^(-2j))/2.

## Prune every nonbinary index

If an odd prime l divides j, let X=P_(j/l)≥17. Then P_j=T_l(X) where T_l is the integral Chebyshev polynomial, and
     
    T_l(X)/X = (-1)^((l-1)/2) l mod X².

Indeed only odd powers occur, and T_l'(0)=(-1)^((l-1)/2)l. If T_l(X) were a prime power, both X and the quotient would be powers of the same prime p. The congruence first forces p=l and then forces exact quotient valuation one, hence quotient=l. But T_l(X)≥X^l (expand the even terms of (X±sqrt(X²-1))^l), a contradiction. Hence j is a power of two, and P_1=17, P_(2j)=2P_j²-1.

Conversely if some P_(2^i)=p^e, its Pell solution gives a primitive representation q=A²+2B², since A²-2B²=1. An odd prime dividing q is therefore split in Q(sqrt(-2)), and the primitive norm representation of a split prime power is unique up to sign and conjugation: this ring is norm-Euclidean by rounding each coordinate (squared norm error at most 3/4), and primality of just one of the two conjugate factors follows from primitiveness. Frobenius also uses just one of the two factors: for q=p first, norm p forces that, and the q-Frobenius is its e-th power. Thus this Pell pair agrees with the Frobenius pair up to signs, proving independence.

## A sharper divisor clock

If p divides Q_i then it splits in Q(sqrt(-2)) by the same primitive norm argument. In the field containing sqrt(2), take v=1+sqrt(2); then u=v² and Q_i=0 implies v^(2^(i+3))=-1, so v has order 2^(i+4). If 2 were nonsquare at p, v^(p+1)=Norm(v)=-1 would force p≡-1 mod 8. But then (-2/p)=-1, contrary to splitting. Thus v is already in F_p, and p≡1 mod 2^(i+4). Independently Q_(i+1)≡-1 mod Q_i and each later term is 1 mod Q_i, so the ladder is pairwise coprime. Since Q_(i+1)-1=2(Q_i-1)(Q_i+1) with v_2(Q_i+1)=1, its exact two-adic spacing is v_2(Q_i-1)=4+2i.

Small replay: Q_3=886731088897=257*1409*2448769, so it does not contribute. No general primality assertion is needed for the classification.
