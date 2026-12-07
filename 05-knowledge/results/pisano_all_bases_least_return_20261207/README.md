# Fibonacci clocks: a single digit retains the entire period

This note connects the [12→120 decimal clock and signed five-adic chart](../twelve_120_decimal_fibonacci_packets_20261205/README.md) with the archive's [least-resistance reduction](../paley_least_resistance_runs_one_modular_form_20261014.md) and [minimum legal construction clock](../spectrum_descent_jacobian_20261102/DESCENT.md). The exact notions of “least” differ: least simultaneous return here, shortest legal construction there.

## The same period in any numeral language

Let P(m) be the period of F_n mod m, with P(1)=1. Use Q=[[1,1],[1,0]]. The vector (1,0) and its image give a basis over every Z/m, so returning the initial Fibonacci pair is equivalent to Q^t=I mod m. No preperiod is possible because det Q=−1.

Writing those residues in another numeral base changes nothing. Asking for the last k base-B digits changes the actual modulus to B^k. In fact **the k-th digit by itself already has least period P(B^k)** for every B≥2 and k≥1 (leading zeros understood).

- B≥3: Suppose a shift t fixes that single digit, and let d_n be the ordinary integer difference of the two residues in [0,B^k). Equal digits put them in the same bin of width B^(k−1), so |d_n|<B^(k−1). The recurrence error d_(n+2)−d_(n+1)−d_n is an integer multiple of B^k with absolute value <3 B^(k−1)≤B^k. It is zero. Thus d_n is a periodic integer Fibonacci recurrence. Its two characteristic roots have absolute values different from one, so d_n=0. The shift fixes the whole residue.
- B=2: Write P=3·2^(k−1); k=1 is direct. For k≥2, Q^(P/2)=I+2^(k−1)M with M invertible mod 2. For k=2 use Q³−I=2Q; for k=3 use Q⁶−I=4Q³; larger k follow by squaring. The XOR of the observed digit at n and n+P/2 is therefore the first coordinate of M Q^n e_2 mod 2, a nonconstant stream of exact period 3. Indeed M commutes with Q and sends the initial vector to a nonzero vector, and Q cycles the three nonzero vectors. Hence the digit itself cannot have period P/2 (its XOR stream would be zero), or P/3 (the XOR stream would inherit a power-of-two period). Every proper divisor of P divides one of those two.

Thus a very lossy observation at one instant can be lossless for the *return clock* of the trajectory. This is a positive counterpart to the [Walsh observation limit](../fourier_compression_selector_20261207/README.md): repeated measurements under a known transfer are not the same as one fixed observation of an arbitrary object.

## Why the prime examples split, and why 6 is separated from the rest

For odd p≠5 the roots of X²−X−1 are distinct. If 5 is a square mod p (p≡±1 mod 5), both roots are in F_p and P(p) | p−1. If 5 is a nonsquare (p≡±2 mod 5), Frobenius exchanges them; each has norm −1, hence P(p) | 2(p+1) but P(p) does not divide p+1. In particular 4 divides the latter periods (their 2-valuation equals that of 2(p+1)). Equality with the bound is not automatic. Examples: P(11)=10, P(19)=18, P(29)=14, P(7)=16. The mechanism is split versus inert, not simply prime versus composite.

At the ramified prime 5 the eigenvalue 3 has order 4 and the nontrivial Jordan part has order 5. This gives P(5)=20; the exact lifted order is P(5^a)=4·5^a (Q^20−I has entry F_20=6765 of 5-valuation one). CRT gives P(lcm(m,n))=lcm(P(m),P(n)), even for noncoprime m and n. Thus P(12)=lcm(6,8)=24, P(20)=lcm(6,20)=60, P(10)=60 and P(50)=300. In particular P(10) is 60, not 10; P(11)=10. Composite moduli may shrink, e.g. P(121)=110 and P(21)=16.

The classic [6m bound](https://math.uni-paderborn.de/fileadmin-eim/mathematik/AG-Computeralgebra/Preprints-elsenhans/Fibams3.pdf) has an exact second tier:

    P(m)/m = 6 iff m=2·5^j, j≥1.
    Otherwise P(m)/m ≤ 4, with equality exactly at
       m=5^j (j≥1) or m=6·5^j (j≥0).

Proof: each local ratio at an odd split prime power is strictly below 1, and each at an inert prime power is at most 2+2/p≤8/3. These bounds use P(p^e) | p^(e−1)P(p). Every odd-prime clock is even by determinant; every inert clock is divisible by 4. In CRT each new odd split clock reduces the product ratio; a further inert clock when an inert or 5-clock is present contributes net at most (8/3)/4=2/3. Without a 5-part, the ratio is at most (8/3)(3/2)=4, with equality only at m=6 (p=3 and a=1 at 2; for a≥2 the 2-clock already shares a factor 2 with the inert clock). If no inert prime is present the no-5 bound is at most 3/2. With a 5-part start at ratio 4; adding 2 gives 6 with gcd(3,4·5^j)=1; adding 2^a for a≥2 instead gives at most 3. Any further odd prime to the 6-ratio case gives at most 4, with equality only for 3^b, where P(3^b)=8·3^(b−1) and the shared gcd is 4·3^min(1,b−1). The top tier requires a free factor 3 from the binary clock; an extra clock either shares time already paid for or costs too much modulus.

## Exact growth through the digit tower

Let B=Πp^e_p, r_p=P(p), and t_p the minimum entry valuation in Q^r_p−I. For odd p binomial lifting gives P(p^k)=r_p p^max(0,k−t_p), with no assumed nonexistence of exceptional Wall–Sun–Sun primes. For 2 the same formula uses r_2=3,t_2=1 by the explicit calculation above. Indeed the first binomial increment has valuation exactly t+1 and higher terms strictly higher for odd p, and powers coprime to p retain the leading valuation.

Set b_p=max_(q|B) v_p(r_q) including q=p. Then for p|B the exact p-exponent in P(B^k) is

    max{b_p, v_p(r_p)+max(0,e_p k−t_p)}.

Primes outside B keep their valuations in lcm_(p|B) r_p. Consequently P(B^(k+1))=B P(B^k) from k≥max(1, max_p ceil[(t_p+b_p−v_p(r_p))/e_p]). This is a maximum of a flat shelf and a linear ramp, a literal version of the archive's alternation of flat and growth zones, not an assertion of the same curve. The shelves represent precision paid for by another clock. Decimal digit clocks are 60,300,1500,15000,…; 5 already supplies 2² to the lcm before the binary clock outgrows that supply. Binary clocks are 3,6,12,…; base-5 clocks are 20,100,500,….

## Inverting least return without searching moduli

Let G(t)=gcd of the entries of Q^t−I, so P(m)|t iff m|G(t). This is an exact order adjunction on divisibility, with P preserving lcm and G preserving gcd. The maximal compatible modulus has a simple Fibonacci/Lucas recipe:

    For odd t, G(t)=2 if 3|t, 1 otherwise;
    G(2r)=F_r for r even, and L_r for r odd.

The odd rule follows from determinant and the mod-2 order 3. For the even rule, Q^(2r)−I=Q^r(Q^r−Q^(-r)). Cayley–Hamilton gives Q^r+(-1)^r Q^(-r)=L_r I, and Q^r=F_r Q+F_(r−1)I. Thus the two entry gcds come from F_r(2Q−I) and L_r I. The first fixed matrix has entry gcd one.

The search for *exact* t now starts at a target-selected source: take divisors of G(t) and discard those dividing any G(t/ℓ) for primes ℓ|t. This is in the spirit of [Dishong–Renault's inverse Pisano problem](https://msp.org/involve/2018/11-5/involve-v11-n5-p04-p.pdf). Every even t≥6 has P(G(t))=t: put t=2r, and all proper divisors d are ≤r. For even d≤r, G(d)≤L_floor(r/2) when r≥4; for odd d, G(d)≤2. These bounds are strictly less than G(2r) for odd r≥5 and even r≥6 (use F_(2s)=F_s L_s); r=3,4 are direct. The only odd periods are 1 and 3; 2 and 4 fail. Examples: G(10)=11, G(18)=76, G(24)=144, and G(60)=832040. The same return has multiple sources: 19 and 76 have true period 18; 12 and 144 have true period 24.

Original least-resistance comparison: combining obligations takes the least common multiple, even where the numerical size grows. In the reverse direction, a target time determines a maximal source by gcd. That is exactly the kind of target-to-source law desired in Chan–Pak. It works here because a return is divisibility of *all entries of Q^t−I*, not because of any universal rule that local residue solutions become absolute witnesses. A Hamiltonian count is an absolute scalar, and the relevant port constraints have not been shown to admit such an adjunction.

## Exact controls

Integer orbit tests of all m≤6000 reproduced both extremal tiers and the strict gap (4,6). Checking all bases B=2,…,40 and k≥1 with B^k≤30000 gave 142 single-digit tests and no smaller period. These controls do not substitute for the proofs. See check.py.
