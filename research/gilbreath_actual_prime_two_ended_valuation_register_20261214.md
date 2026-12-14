# Two opposite valuation clocks identify the cone inside an actual prime packet

**Unconditional, translated packets.** For any m≥2, any common modulus M≥1, and any two distinct primes p,q (one can be 2), there exists a fixed pattern of m consecutive primes recurring infinitely often whose half-gap triangle is positive, divisible by M, and whose cells, after dividing by M, have two valuation marks that recover the left and right prime labels of their cone. One may independently assign the first s and t unit digits at the two ends, for any fixed positive s,t, on the candidate bank. The infinite subsequence selects a fixed subset of that bank.

This refines the archive's [all-hot injective triangles](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_consecutive_prime_all_hot_injective_triangles_erdos_20261214.md): injectivity there compares whole integers using their largest real term. Here the two labels survive separately as short non-archimedean readings, even though the actual comparison signs choose the increasing real chart. Compare the [two-ended gap register](https://github.com/eliottcassidy2000/math/commit/1d24c73500ea3098d31014179d4c272f46493657) and the [anchored figurate gap digits](https://github.com/eliottcassidy2000/abstract-structures/blob/ed0dc1d8fa89b267f4ab9533054b2ba5f5e5566a/abstract-concepts/prime-pythagorean-triangles-figurate-gap-digit-register.md).

## Construct the bank

Let K≥m be large enough for [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://www.impan.pl/shop/en/publication/transaction/download/product/83188#page=2). Give candidate j (1≤j≤K) an increasing p-order a_j, spaced by at least s, and a decreasing q-order b_j, spaced by at least t. Orders are nonnegative. Independently choose a p-unit u_j modulo p^s and a q-unit v_j modulo q^t. By CRT choose r_j in [0,W) with

    r_j ≡ p^a_j u_j mod p^(a_j+s),
    r_j ≡ q^b_j v_j mod q^(b_j+t),

where W=p^(max a_j+s)q^(max b_j+t). Set w_j=r_j+W B^j for an integer B>2^(m+1). The two congruences remain, and w_(j+1)/w_j>B/2>2^m. Let C be any multiple of M and every prime up to K. Use the admissible shifts 2C w_j: each prime at most K sees only offset zero, and a larger prime cannot be covered by K offsets. Theorem 1 with g=1 gives fixed indices j_1<…<j_m for which n+2C w_(j_i) are consecutive primes for infinitely many n.

## Read the two ends

Let g_i be the half-gap of the i-th and (i+1)-st retained primes, and D denote successive absolute differences. At depth d in the half-gap array, put h=d+1. Then

    (D^d g)_i / C
      = Σ_(l=0)^h (−1)^(h−l) binom(h,l) w_(j_(i+l)).

Indeed the real largest term has coefficient +1. All earlier terms together in absolute value are at most (2^h−1) times the next-largest w, less than the final w. Thus all signed differences of all orders through m−1 are positive; applying absolute differences gives the same array.

Modulo p^(a_(j_i)+s) every term except the first vanishes, so the p-order is exactly a_(j_i), and the unit modulo p^s is (−1)^h u_(j_i). At q only the last term survives after normalizing by q^b_(j_(i+h)); the q-order is b_(j_(i+h)), and the unit modulo q^t is v_(j_(i+h)). Normalizing by C is permitted because it is fixed and divides every cell; for the original heights add the corresponding order of C to each valuation. The valuation pair names both candidates, and among the retained indices it identifies the depth and position of the cell. Thus this is two-ended decoding, not just a count of wheel colors.

Finite replay: with s=t=2, orders 2j and 2(K+1−j), all subsets of sizes ≥2 for K=3,…,8, for (p,q)=(2,3),(3,5),(5,2),(7,11), checked 11,256 cells by signed subtraction and direct valuation/unit extraction. The proof of recurrence is the prime theorem, not that finite replay.

## What this precludes

Take M divisible by 2 and any finite list of odd primes. For any fixed depth d and prescribed length r, m≥d+r+1 gives r consecutive **positive** entries divisible by all those moduli, arbitrarily far to the right. Their entire supporting prime span is a fixed constant depending on the chosen packet; eventually every supporting gap lies below c(log X)^2 for any fixed c>0. Thus a local Cramér-scale cap cannot make a position-independent finite maximum-run bound true, even for simultaneous parity and all those divisibility colors. A run bound growing with launch, concentrated on a distinguished collar, or counting density is not contradicted. The construction makes no claim about the least prime launch or about Gilbreath's fixed first column.
