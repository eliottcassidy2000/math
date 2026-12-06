# Cullen–Woodall rails, balanced limbs, and two meanings of 3/2

Combine the [November signed Cullen–Woodall clocks](../cullen_woodall_signed_collatz_clocks_20261127/README.md), [Gaussian certificates](../cullen_woodall_gaussian_affine_moore_20261202/README.md), [ghost-sheet rails](GHOST-COLLATZ-TWIN-RAILS.md), [actual prime-plus-r-free counts](RECIPROCAL-WEIGHTS-AND-TOURNAMENT-CURVATURE.md), and [three-port F=U+S packets](PRIME-FACTOR-FERRERS-THREE-PORTS.md). Cullen and Woodall always denote the two number families, not only their prime members.

Write Y_n=n2^n, C_n=Y_n+1 and W_n=Y_n−1. Put
```
A(N) = # {N=p+2s, p prime, s squarefree},
B(N) = # {N=2p+s, p prime, s squarefree},
C(N) = product over odd ℓ not dividing N of (1−1/[ℓ(ℓ−1)]).
```
Here s≥1, including 1. The previous prime-plus-squarefree theorem is uniform on odd N: A(N)~(3/4)Li(N)C(N) and B(N)~Li(N/2)C(N). The product has a uniform positive lower bound. Thus A(C_n)/B(C_n) and A(W_n)/B(W_n) both tend to 3/2 as n→∞, irrespective of either target's primality. One 3/2 is a count ratio from the real interval and the dyadic squarefree gate; the other, Y↦3Y/2, is an exact movement of both flanks by opposite Collatz branches. They are different mechanisms. For example the old trajectory W_3,C_3 = 23,25 goes to 35,37 and then 53,55. The next section connects the mechanisms at the level of **actual count correlations** rather than equating them.

## 1. The triangular clock, without freezing the phase

For every finite odd modulus D, Y_n is exactly uniform modulo D over a complete period of the modular sequence. The same is true when n is restricted to any fixed dyadic residue class. This extends the older common-clock result in a different direction: there, freezing one common clock can freeze digits at smaller primes; here, integrate across those digits in increasing-prime order.

Proof. Take a period T divisible by D and by ord_(ℓ^e)(2) for each ℓ^e||D. Components of n modulo prime powers in T are independently uniform. For any target ℓ^e, freeze all smaller-prime components. They determine n mod ord_ℓ(2), since ord_ℓ(2)|ℓ−1. Within this phase the map n mod ℓ^e↦n2^n mod ℓ^e is a permutation: mod ℓ it is scaling by the fixed 2-phase; at each subsequent digit, if n'−n is divisible by ℓ^k and by ord_ℓ(2), then 2^(n'−n)≡1 mod ℓ^(k+1) by binomial lifting. Hence
```
Y_(n')−Y_n ≡ (n'−n) 2^n   (mod ℓ^(k+1)).
```
Each new digit enters with a unit coefficient. It is immaterial that some larger-prime periods depend on this prime, because those coordinates are handled later. The same proof works after adjoining a fixed power of 2 to T. In particular all prescribed finite odd-prime valuation patterns for the flanks, with at most one nonzero flank valuation per prime, can be imposed by choosing the corresponding residues of Y_n.

If the index n is itself sampled among primes, the same argument with the prime number theorem for fixed arithmetic progressions gives uniform independent **units** at the selected odd prime powers in the limit. This is a version for prime indices, not for prime Cullen or Woodall outputs.

Immediate consequences on unrestricted indices:
- The ordered pair (C(C_n),C(W_n)) has an exchangeable limiting distribution. Every finite odd-prime truncation is exactly exchangeable by Y↦−Y, and the tails converge uniformly.
- The means of A(C_n)/Li(C_n) and A(W_n)/Li(W_n) are both 6/π² in the limit. Each odd local factor has mean 1−ℓ^(−2), and the dyadic 3/4 completes the Euler product.
- There is no pointwise equality between the two signs. If c_* is the product over all odd ℓ of (1−1/[ℓ(ℓ−1)]), the limsup of C(C_n)/C(W_n) is 1/c_* and its liminf is c_*. To approach the upper extreme, force all primes of an increasing finite wheel to divide C_n and none to divide W_n; the lower extreme exchanges signs. Uniform tails and the bound c_*≤C(N)≤1 prove optimality. This applies also to actual same-placement counts A(C_n)/A(W_n), since Li(C_n)/Li(W_n)→1.

## 2. Opposite-flank count covariance flips at one Collatz lap

For each fixed nonnegative lap j, and n large enough to run it, use Y_(n,j)=(3/2)^j Y_n. Normalize the actual A counts of the two flanks by their individual Li values and their limiting means along that lap. For j≥1 the factor at 3 is constant, because the new center is divisible by 3; for j=0 it is governed by the triangular clock. At ℓ≥5 write R=3/2 mod ℓ. The plus factor at lap j is exceptional when Y_n=−R^(−j), and the minus factor at lap k when Y_n=+R^(−k). Each has probability 1/ℓ; their exceptional slots agree iff R^(k−j)=−1.

The normalized prime-plus-squarefree factor is 1+(ℓ I−1)/[(ℓ−1)(ℓ²−1)], with I the exceptional-slot indicator. Therefore the mean product of the two normalized counts equals the product over ℓ≥5 of
```
1+[ℓ [R^(k−j)=−1]−1]/[(ℓ−1)^2(ℓ²−1)^2].
```
At (j,k)=(0,0) include the same negative factor for ℓ=3. If either lap is positive the factor at 3 contributes no covariance. Independence is the triangular clock theorem, and uniform absolute convergence plus the prime-plus-squarefree asymptotic justifies passage to actual counts.

**Same lap:** the exceptional slots are disjoint everywhere, so the covariance is strictly negative. **Adjacent laps:** coincidence occurs only at ℓ=5, since 3/2≡−1 iff ℓ divides 5. Its positive term is 1/2304. The total possible loss from the remaining primes is bounded by
```
sum_(m>=7) 1/[(m+1)^2(m−1)^4]
≤ sum_(j>=6) 1/j^6 ≤ 1/6^6 + 1/(5·6^5) < 1/20000.
```
Use product(1−x)≥1−sum x to see that the positive contribution dominates. Thus one signed Collatz lap changes **negative opposite-flank covariance to positive covariance**. This is unconditional for normalized actual prime-plus-squarefree representation counts; it is not a claim about the two Cullen/Woodall outputs themselves being prime. The same normalized statement applies to B counts since they have the same odd factors.

## 3. The balance filter has two different meanings depending on its port

The old F=U+S classification is p, p³, p²qr with distinct primes in the last shape, for integers at least 2. Consequently:
- If the **squarefree payload s** must itself be balanced and nonunit, it must be prime. Both assignments of the coefficient 2 then count the very same strict Lemoine representations, by swapping the prime names (with or without the shared distinctness convention). The ratio is exactly 1 where nonzero, not 3/2. If one chooses to extend balance to the unit, handle the single s=1 term separately in each count.
- If the **actual doubled limb 2s** is to be balanced, while s stays squarefree, then either s=1 and 2s=2, or s=2qr with q,r distinct odd primes. Indeed v2(2s)≤2, so the only possible balanced composite is 4qr. This changes the equation to N=p+4qr, plus the optional N=p+2 boundary. Dividing the doubled limb first and testing F=U+S do not commute.
- In N=2p+s the doubled prime 2p never satisfies F=U+S, including p=2 (where the limb is 4). In contrast, removing the factor 2 by returning to an even target yields the binary Goldbach reading when the squarefree payload is required to be balanced and nonunit.

These are exact classifications, not proofs of universality for Lemoine, Goldbach or the new semiprime limb. They separate the three port rules: unrestricted squarefree (where 3/2 is proved), balanced squarefree (where the asymmetry vanishes by commutativity), and balance *after* doubling (where a different almost-prime shape is required).
