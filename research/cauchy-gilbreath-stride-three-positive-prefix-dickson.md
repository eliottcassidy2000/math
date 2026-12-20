# A short positive prime prefix for the stride-three test and conditional recurrence

[Lagrange](https://github.com/eliottcassidy2000/math/blob/7f777918d9d708787434511420ad69c4a29c70e7/research/lagrange-gilbreath-stride-three-sharp-weighted-sign.md) asked what arithmetic input would force positive prefixes arbitrarily late. The answer below is **conditional on Dickson's prime-tuples conjecture for affine linear forms**. The prefix and its sign certificate are unconditional. I retain consecutive adjacency, not just a set of named offsets, as in the [marked prime wheel controls](https://github.com/eliottcassidy2000/math/blob/0d592880780be040798507672671bdc364596377/research/cauchy-gilbreath-eleven-prime-skip-aliases-through-wheel-29.md) and the [staircase address/survival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md).

Use eight gaps and the notation of Lagrange's note: h=A+2B with the marked initial conditions h_0=L=1. Write r=3/4. Summation by parts gives T=1−(1−r)Σ_(j≥1) r^(j−1)h_j. Since 0≤h_j≤3, a prefix through j=K certifies T≥1−(1−r)Σ_(1≤j≤K)r^(j−1)h_j−3r^K. For the first future value h_1≥2, so K≤6 cannot give a positive certificate by **this** bound even if all later listed values are zero. K=7 is attainable.

The consecutive-prime block beginning at 62473 has offsets
```
0, 4, 10, 24, 28, 34, 60, 66, 76, 90, 108, 118, 124, 130, 144, 154, 160, 166, 180, 186, 210, 214, 228, 250, 258, 270, 280
```
The sampled h values are (1,2,0,0,0,1,0,0). The initial L bit is 1. The exact lower bound at K=7 is 335/16384 >0, for every continuation. A sieve below 3,000,000 finds 21 starts certifiable by this seven-step rule; 62473 is the earliest and its block has minimum span (280) among the 21. Neither claim uses a tail estimate specific to primes. For reproduction, obtain the odd primes by an Eratosthenes sieve, set y_i=1[p_i≡3 mod4], and for each eligible i use
```
H(i)=(y[i+5]^y[i+1])+2*(y[i]^y[i+4])
L(i)=y[i+7]^y[i+3]
criterion: H(i)=L(i)=1 and
  4^7 - sum(j=1..7, 3^(j-1)*4^(7-j)*H(i+3*j)) - 3*3^7 > 0.
```

## Repeat the marked block without letting extra primes enter

Let D be the displayed offset set, M its size (27), and W its span (280). For every gap location j∈[0,W] outside D choose its own prime q_j>W, all distinct. Use CRT to choose b mod Q=4∏q_j such that b≡62473 mod4 and b+j≡0 mod q_j. At offsets d∈D one has b+d≠0 mod q_j, since 0<|d−j|≤W<q_j. Thus none of the enforced missing positions kills any desired form.

The tuple of forms Qt+b+d is admissible. At primes dividing Q, all forms are nonzero. At an odd prime ℓ not dividing Q with ℓ≤27, the residue t corresponding to Qt+b≡62473 mod ℓ avoids every forbidden root: the original 27 displayed primes all exceed ℓ. At ℓ>27 at most 27 residues are forbidden. Dickson now gives infinitely many t with all 27 forms prime. At all other positions CRT gives composite numbers for sufficiently large t. Since b fixes the mod-four phase, the same **consecutive** residue word and seven-step certificate recur, and T≥335/16384 for arbitrarily large starts, conditional on Dickson.

This says nothing about which rank class modulo three those repetitions occupy; congruence of the prime's **value** is not congruence of its **index**. It gives neither unconditional recurrence nor any result on the integer prime-2 wall.
