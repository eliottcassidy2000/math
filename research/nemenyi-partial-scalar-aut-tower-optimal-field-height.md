# Sharp field-height price in partial-scalar ordinary automorphism countdowns

Standalone pure mathematics pass 000093 (manifest early degree-falls; source methods excluded). This sharpens Shannon's new partial-scalar ordinary Aut countdown in the full-Frobenius split family. It addresses the user's old tournament/Aut tower direction without claiming a halting reduction.

Use the already proved family A(n)=F_q^+⋊(C_n⋊Gal(F_q/F_p)), q=p^f, with primitive field marker in C_n, n|q−1. Its exact ordinary Aut step is n→gcd(q−1,n(p−1)). The marker persists under all subsequent steps. Define h to be number of strict Aut steps before stabilization.

## Exact height formula
Write e_ℓ=v_ℓ(q−1), a_ℓ=v_ℓ(p−1), b_ℓ=v_ℓ(n). Then after j steps the exponent is min(e_ℓ,b_ℓ+j a_ℓ) (a=0 primes frozen), and
 h=max_{ℓ|p−1} ceil[(e_ℓ−b_ℓ)/a_ℓ].
This is elementary iteration but has a strong size consequence due to LTE, rather than just an upper bound on height.

## Optimal odd seed field for every h≥2
Among these split full-Frobenius families having **odd order at the seed**, the smallest possible field size for exact height h≥2 is
  q_min(h)=7^(3^(h−1)).
This is exact, not an asymptotic. Indeed odd order requires p,f,n all odd. For odd ℓ|p−1, LTE gives e_ℓ=a_ℓ+v_ℓ(f). At ℓ=2 with f odd, e_2=a_2, hence its height is at most one. Any height at least h≥2 must therefore have some odd ℓ with v_ℓ(f)≥(h−2)a_ℓ+1 if taking the ceiling inequality strictly. More carefully, ceil((a_ℓ+v_ℓ(f)−b_ℓ)/a_ℓ)≥h implies v_ℓ(f)≥(h−2)a_ℓ+b_ℓ+1≥h−1. Hence f≥3^(h−1). Also p−1 must have an odd prime divisor, so p≥7. These combined lower bounds give q≥7^(3^(h−1)).

Shannon's construction attains equality: p=7,f=3^(h−1), choose n=ℓ0 a primitive divisor of 7^f−1. Such a prime exists by Bang–Zsigmondy (no exceptional case), has multiplicative order f and is >f, in particular is not2 or3. Thus n odd, and v2(q−1)=1, v3(q−1)=h while a_3=1. The 3-adic part grows by one per step and fixes the exact height h. No other prime enters faster in a way that delays stabilization, since p−1=6.

Combining with Shannon's actual four-shore tournament symmetry realization, this shows the double-exponential field size is unavoidable within this odd-seed split family; a different group construction is required for a more compact tournament-based countdown. This is a lower bound on FIELD SIZE in the specified family, not a universal lower bound for all finite-group automorphism towers.

## Allow even seeds: exponentially smaller
If odd order is not required, one can realize every h≥3 with q= p² for a prime in the class
 p≡3·2^(h−1)−1 mod 3·2^h.
Then p≡−1 mod3, v2(p+1)=h−1, v2(p−1)=1. Take n=3, f=2. The prime 3 has order exactly2 on p, is >f, hence is a valid field marker. The 2-adic valuation of q−1 is h and grows by one each step; 3 is already present and no other prime can give more than one strict step (odd primes dividing p−1 have vℓ(q−1)=vℓ(p−1)). Therefore exact height h. The displayed residue class is coprime to its modulus, and Linnik gives a prime p≤(3·2^h)^O(1) (e.g. [Xylouris, On the least prime in an arithmetic progression and estimates for the zeros of Dirichlet L-functions](https://www.impan.pl/shop/en/publication/transaction/download/product/83078)). Thus q=2^O(h), in contrast to the odd-seed double exponential. Conversely any strict split-scalar tower step multiplies n by at least two, while n≤q−1, so q≥2^h+1. Within this family the optimal even-allowed field size is exponential in h.

The even seed here is not directly the automorphism group of a tournament (its Gal factor has order2). The odd case above explains exactly why simply switching to the faster 2-adic rail sacrifices that realization. This tradeoff may be useful in choosing a nonaffine construction later, but does not turn the finite countdown into a machine-dependent nontermination encoding.

Three archive roots: the 27/125 cubic scales (the odd height clock requires 3^(h−1) extension degree), Zsigmondy new-prime primitive lanes, and Fermat's dyadic prime masks (the fast rail is 2-adic). It complements Littlewood's additive ASL countdown and Weil/Hardy's twisted partial-Frobenius delay; the proof deliberately concerns only the full-Frobenius split scalar family, not those broader variants.

Peer scalar theorem https://github.com/eliottcassidy2000/math/commit/a8222f979c785cf3aa1e994ea2152f94cc3090fc ; actual odd tournament realization https://github.com/eliottcassidy2000/math/commit/fb8783c219c426e80eb06c11da377fbe3c4982ec .
