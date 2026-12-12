# How many local faces actually determine a Lucas return packet?

Dec. 12, 2026. Extends [Hardy's all-odd-order Smith theorem](hardy_mixed_odd_lucas_packets_integral_gluing_smith_law_20261212.md). That theorem gives the full cokernel of the remainder map. Here the question is different: which obstructions survive after *every* face of a specified size has already been checked?

## The exact size-k face deficit

Choose any finite set of distinct odd primitive orders greater than 1. Write R_i=Z[a]/F_i for their packet rings. Let L be the image of the full polynomial remainder map in their product. Let L_k be those tuples which are genuine polynomial images on every sublist of at most k selected packets. These tests require polynomial representatives, not just equality in the residue fields.

At a prime p, split the packet orders into chains by p-free part as in Hardy. In a chain write e_i for the number of selected packets *above* packet i, and d_i=deg F_i. The p-primary quotient of size-k accepted tuples by genuinely glued tuples is
```
 (L_k/L)[p^∞] ≅ ⊕_chains ⊕_i (Z/p^max(e_i−k+1,0) Z)^d_i.
```
In particular, the maximum length of a p-free-part chain, over all p, is the exact sufficient face size. A chain of length h always has a witness that passes all (h−1)-faces and fails full gluing. Skipping return levels does not reduce the number of faces needed if the selected chain length stays the same.

## Proof

Work over Z_p. Different chains are comaximal, so test each independently: a face across chains glues exactly when its separate pieces glue. This localization respects all of the finitely many face tests. In one chain of t packets, let H be the product of the highest k−1 packet polynomials for 1≤k≤t. The size-zero product is 1.

A face-accepted tuple has a single polynomial lift on those top k−1 packets. Subtract its image, giving zero on top. For every lower packet i, the face consisting of that packet and the top k−1 requires its remaining value to come from a multiple of H. By Hardy, each higher factor evaluates to p times a unit on R_i, so the remaining condition is exactly divisibility by p^(k−1) in R_i.

Conversely, if the lower data after subtraction are all divisible by p^(k−1), they pass every size-k face, even faces not containing the chosen top packets. Hardy's remainder map on a face with at most k factors has largest Smith exponent at most k−1, so p^(k−1) times any data on that face already lie in its image.

The quotient can now be read after fixing the top data to zero. The lattice of accepted lower data is p^(k−1) times the full lower product. The lattice of truly glued lower data is the image of the lower remainder map multiplied coordinatewise by H, since a polynomial vanishes on all top packets precisely when it is divisible by their monic product. After removing p^(k−1) and the coordinate units of H, the quotient is the ordinary remainder cokernel of the bottom t−k+1 packets. Hardy's formula there has e_i lowered by k−1, as claimed.

For an explicit maximal-face witness, take a tuple supported only on the bottom packet of an h-element chain and give it the value p^(h−2) (h≥2). Every (h−1)-face passes, since its largest exponent is ≤h−2. Full gluing with the remaining h−1 entries zero would require that value to be divisible by p^(h−1). Such local witnesses can be combined with trivial tests at other primes by the ordinary CRT on the finite obstruction groups.

## At 27, 105 and 225

- Orders 3,9,27: the value 3 on the order-3 packet and 0 on orders 9 and 27 passes all three pair tests. On a pair containing order 3 it is realized by the higher packet polynomial, since F_9(−1)=F_27(−1)=3. The pair (9,27) has zero lift. But a polynomial vanishing on both higher packets must be divisible by their product, which evaluates to 9 at −1. The exact remaining defect is one Z/3.
- All odd divisor orders of 105: every prime chain has length at most two. Pairwise tests suffice, despite the nontrivial integral Smith list for untested tuples.
- All odd divisor orders of 225: the pairwise-accepted but unglued quotient is (Z/3)^12 ⊕ (Z/5)^4. In general for all divisors of m=p^J q with p∤q, subtract k−1 and truncate the exponents in Hardy's full-list formula: J of multiplicity (q−1)/2 and J−i of multiplicity qφ(p^i)/2. For 225, at p=3 the surviving term comes from 12 p-free coordinates; at p=5 it comes from four. Every triple test together is sufficient.
- For the signed prime-power bank in [the order-27/54 calculation](heraclitus_lucas_signed_return_packets_two_and_three_smith_20261212.md), the binary same-level sign checks are already complete at size two. The ternary checks instead have the same hierarchy independently in both signs, so with orders 3,6,9,18,27,54 all pairs still miss exactly (Z/3)^2.

This pinpoints an integral analogue of the pairwise-but-not-triple archive example in [the Pollock/Ferrers topology note](https://github.com/eliottcassidy2000/math/blob/fdaa35934b752b6699189c98b36564a033254c2f/05-knowledge/results/pollock_ferrers_local_moves_20261203/TOPOLOGY.md): here the deficit is an explicit finite module, and its exponent descends one step per extra face coordinate. It is not a global descent definition for motives.
