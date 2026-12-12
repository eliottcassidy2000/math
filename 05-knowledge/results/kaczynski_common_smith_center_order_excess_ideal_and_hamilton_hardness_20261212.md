# A common Smith ordering has an exact excess ideal and an NP-complete height test

2026-12-12. Combine [optimal diagonal-frame height](kaczynski_rank_two_smith_centers_optimal_height_and_crt_row_20261212.md) and [Euler's residue-tree walk](https://app.slack.com/archives/C0CR5PHT4LR/p1797054884024599). For independently prescribed prime profiles, the exact excess cost has a closed formula for any order, but choosing the best common order is already NP-hard with only pair overlaps. This is a limitation of optimal common ordering, not of existence of a marked integer row.

## The exponent excess is exactly subtree fragmentation

At prime p each label i is a marked residue node at cap depth d_(p,i). Let T_p be the union of their root paths, E_p its number of edges and D_p its largest marked depth. For each edge e of T_p, let S_e be the set of labels in its child subtree. For an order π, let b_e(π) be the number of separate contiguous blocks of S_e in π. Then the exact optimal largest Smith exponent for this order is
```
        a_p(π)=2 Σ_(e∈T_p) b_e(π) − d_(p,last(π)).
```
Indeed the local cost is the length of the walk taking shortest tree legs from the root through the order. An edge is entered once for each block of its descendant labels and exited after every such block except the final one if the last label is in that subtree. Subtracting the single-prime minimum yields
```
    a_p(π)−(2E_p−D_p)
       = 2 Σ_e (b_e(π)−1) + D_p−d_(p,last(π)).
```
The CRT row in the earlier note realizes the product height with these exact exponents, so this is also a prime-by-prime formula for the multiplicative excess above the product of the local minima. There is no additional CRT overhead in that frame.

A common optimal order exists exactly when the union of the prefix families has a consecutive-ones ordering with a last label that is deepest at every prime. For any candidate last label, this is the ordinary interval-ordering condition plus the single set of all other labels: require that set contiguous so the candidate lies at one end, and reverse if necessary. As a minimal illustration, make three primes each share precisely one nontrivial deepest-prefix pair: {1,2}, {2,3}, {1,3}. No order realizes all three, and if all shared prefixes have length one, the optimum is exactly the local-minimum product times the square of the smallest prime. Just break the pair belonging to that prime.

## Height minimization encodes Hamilton paths

Given a simple graph G on r≥2 labels, choose a distinct prime p_e>r for each edge e. At prime p_e give all labels cap d_e=L_e+1. The two endpoints of e share one first residue and exactly L_e prefix digits, then split in their last digit; give all other labels distinct first residues different from that pair. Such digits exist since p_e>r. The only descendant sets with more than one label at that prime are the whole root and the pair, repeated for L_e edges of its shared prefix. All caps are equal within a prime, so there is no choice of deepest label. The exact excess at p_e is therefore zero if the endpoints occur consecutively in π, and 2L_e otherwise. It follows that minimizing the common product height is equivalent to maximizing the reward
```
               W(π)=∏_(e∈G whose endpoints are consecutive in π) p_e^L_e .
```

Make those rewards nearly equal on the log scale without needing any unproved prime distribution. Take C=ceil(log₂ max p_e) and B>(r−2)C. For each e let L_e be the least integer with p_e^L_e≥2^B, found by exact integer comparison. Then 2^B≤p_e^L_e<2^(B+C). If G has a Hamilton path, some order earns r−1 factors and W≥2^[B(r−1)]. Otherwise every order earns at most r−2, so W<2^[(B+C)(r−2)]<2^[B(r−1)]. Comparing the product height to the corresponding exact threshold decides the classical Hamilton path problem.

The construction is polynomial size when local centers are supplied as explicit digit strings. Polynomially sized distinct primes can be found by an elementary sieve. For a self-contained size bound, binom(2N,N)≥4^N/(2N+1), whereas each prime contributes at most 2N to that binomial (each summand in its factorial valuation difference is zero or one). Thus π(2N)≥(N log 4−log(2N+1))/log(2N), so taking polynomial N supplies enough primes above r. The chosen depths L_e and the bit sizes of every height and threshold are polynomial. A proposed order can be verified by integer exponentiation and comparison in that representation. Hence the common-height decision problem is NP-complete for explicit digits, even though each local solution is just a depth-first walk in a trie with one shared pair.

Two different problems therefore sit on the same marked chart. The feasibility of any chosen CRT gluing is elementary; asking for the **least** global height couples the prime orderings and can encode a combinatorial search. This is about the specified diagonal Smith frame, not a statement about minimal coefficients across arbitrary changes of basis or a completed absolute-shtuka theory.
