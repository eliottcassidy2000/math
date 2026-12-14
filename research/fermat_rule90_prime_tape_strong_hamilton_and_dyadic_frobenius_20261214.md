# Prime Rule 90, strong Hamilton height, and a dyadic Frobenius defect

**Three exact finite statements, not three conjecture solutions.** Gilbreath's half-gap parity is a sheared Rule 90 triangle. Its additive lift has a precise integral defect, realized in unmarked Hamilton-path counts of strongly connected tournaments. The defect is a toy Frobenius comparison, not a computation of absolute shtuka cohomology.

Start with [marked K4 XOR](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md), [actual odd-route vs Lucas provenance](https://github.com/eliottcassidy2000/math/blob/60226af6748a4c2054446a282c48bd789a76c874/research/fermat_gilbreath_odd_route_bijection_actual_prime_mismatch_20261214.md), and the archived [two-singleton cyclic wrap and integral cut spectrum](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_first_geometric_seven_20261114/CUT_SPECTRUM.md). The latter already supplies the wrap; the work here chooses the two four-vertex palettes, combines them with a marked automaton, and computes the lost digits and an independent 7-adic lane. It does not claim a new minimal tournament for a previously unobserved height.

## 1. An ordered join gives a prime gap height register; a cyclic wrap makes it strong

For a tournament B with h(B) Hamilton paths, put
`c(B)=sum_{I subset V(B)} h(B[I])*h(B[V-I])`, allowing the empty path (height 1). The ordered join is multiplicative for both h and c: a path must visit its nonempty blocks in increasing order, and an ordered pair of paths that partition the sites can be chosen blockwise. Wrap a nonempty B with two singleton sites x,y and arcs B→x→y→B. The tournament is strongly connected. Either x immediately precedes y (an ordered two-path partition of B), or y starts and x ends (one Hamilton path of B). Thus the ordinary, unmarked count is h(B)+c(B).

The transitive K4 has (h,c)=(1,16). Let the strong K4 have cycle 0→1→2→3→0 with diagonals 0→2 and 1→3. It has five Hamilton paths, two cyclic and two transitive triples, so c=2·5+2·(3+3+1+1)+6=32. For an ordered word of M such blocks containing k strong blocks and t additional singletons, the wrap therefore has

    H = 5^k + 2^b,  b=4M+k+t.

In particular for any k>=1 and b>=5k the formula is attained on a strong tournament on b−k+2 vertices (k strong blocks and b−5k singletons). For a fixed block layout, the count modulo 8 gives k mod 2: 1 for even k, 5 for odd k. This is not the archive's eight-relabeling bound; 8 here is a modulus. More generally, with padding chosen so b>=s+2, H mod 2^(s+2) reads k mod 2^s, since v2(5^a−5^c)=2+v2(a−c) for a≠c. The map x→5^x extends continuously from the integers to Z_2 and identifies it with 1+4 Z_2, after dividing out the above precision shift. This is an exact continuous completion of the discrete *exponent* register.

Unwrapped, k ordered strong blocks have h=5^k exactly (empty join at k=0). Taking the larger count divided by the smaller realizes absolute difference on exponent heights; physically cancel the same number of blocks. Equivalently h_new=h_left*h_right/min(h_left,h_right)^2. Joining without that cancellation implements *positive addition* on exponents instead. Those two maps agree modulo 2 on exponents, but in general disagree at greater precision. A 2-adic completion has no order comparison giving a Gilbreath height bound; the mark specifying which side was larger is not supplied by that completion.

## 2. Rule 90 and the single lost midpoint digit

Let g_j=(p_(j+1)−p_j)/2 for consecutive odd primes, and b_j=g_j mod 2. If S advances one tape position, the parity of the integer difference array at depth d is (1+S)^d b over F2. Indeed place b_j at site 2j of a Rule 90 row, with other sites zero. Its time-t value at site 2j+t is the parity at (j,t), by the two-parent XOR rule. This relation does not identify a Lucas coefficient with an integer dominant origin.

The positive additive lift at (j,d) has exponent sum_i binom(d,i)b_(j+i). It is a tournament register by repeating the top blocks with those multiplicities and wrapping. At d=2^r, r>=1,

    (1+S)^d = 1 + S^d + 2 S^(d/2) U_d(S),
    where U_d(S)≡1 modulo 2 after factoring S^(d/2) in the Laurent ring.

Indeed v2(binom(2^r,i))=r−v2(i) for 0<i<2^r: the remaining factor binom(2^r−1,i−1) is odd. Thus all interior coefficients are even and exactly the midpoint coefficient is 2 mod 4. At mod 16 of the *Hamilton count* the positive lift is the two-endpoint count times 9 if the midpoint bit is odd, and equal to it otherwise. This is a comparison of two additive lifts, not an inference about integer Gilbreath heights.

At s exponent bits only indices divisible by 2^max(0,r−s+1) contribute: exactly 2^min(r,s−1)+1 addressed bits. For unrestricted binary inputs each is necessary to determine the exponent residue, since changing that bit alone changes a nonzero coefficient. Prime bits are not assumed independent. On the first 16,384 actual prime gaps through 180,533, at age 4,096 there are 12,288 valid windows, of which 7,200 have the mod-16 midpoint defect. It occurs infinitely often at every fixed dyadic age: the mod-4 class of consecutive odd primes changes infinitely often, since each class has infinitely many primes, and the midpoint index is just a fixed translation. The first example already occurs on half-gaps (1,1,2) from primes 3,5,7,11: arithmetic exponents 1 and 3 give 5 and 13 mod 16, while the exact integer apex is 1. The integer comparison/cancellation cannot be dropped.

## 3. Exact finite Frobenius loss, and an independent 7-adic direction

On the marked cyclic module Z_2[S]/(S^N−1), map S→S^2 as the Adams lift of Frobenius. Transport of (1+S) by its d-th monomial lift gives 1+S^d; iterating the cellular update gives (1+S)^d. For dyadic d>=2, the difference divided by 2 reduces to the single shift S^(d/2) mod 2. This remains true even if the shifts coincide modulo N. A permutation matrix is invertible, so the divided difference is invertible over Z_2 (its determinant is odd). The undivided error is **exactly twice an automorphism**, on every N, not merely “even.” In particular, over (Z/2^s)^N the agreement submodule consists exactly of vectors divisible by 2^(s−1). This is a finite cyclic integral failure test for an attempted Frobenius comparison. In the actual [Habiro construction](https://arxiv.org/abs/2412.04241) Frobenius enters the gluing of series at roots of unity; no functor from our cyclic registers to those gluing maps has been constructed.

In the strong tournament family 5^k+2^b, reduction mod 7 shows 7 divides H iff k is odd and b≡k mod 3: 5≡−2 and the powers of 2 form the subgroup {1,2,4}. With b=k+3m and k odd,

    H = 2^k (8^m − (−5/2)^k).

For any fixed odd k, the unique m class modulo 7^(r−1) achieving 7^r divisibility exists because 8 generates 1+7 Z modulo 7^r (v7(8^u−1)=1+v7(u)). Avoid its unique lift to the next modulus to prescribe exact valuation r, while making b large by adding full periods. Hence a fixed 2-adic payload 5^k may be kept at any prescribed finite precision while the 7-adic valuation is tuned independently, subject to the odd k condition. This gives a concrete attained 7p instance at k=1,b=7, namely H=133=7·19, by a strong tournament on eight vertices. It is the least 7-divisible value in *this family*, not an extremum across all tournaments. The subset DP checks 133 directly. This does not establish that the quotient is prime in infinitely many instances or solve [Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Replay and next comparison

Path DP on subsets gives (1,16), (5,32), H(8-vertex wrap)=133, and H(wrap of the two K4 blocks)=517. Independent cyclic coefficient replay checked all N in {1,2,3,4,5,7,8,12,16,17,32} and depths {2,4,8,32,256} mod 4. To repeat the prime sample, sieve through 200,000, take the first 16,385 odd primes, form 16,384 parity half-gaps, and count odd midpoint bits in the slice [2048,14336). A useful next step is to find a *signed, shared comparison* that transports the exact cancellation together with the dyadic midpoint defect. In particular, it must distinguish positive even skipped siblings from zeros: the known actual-prime persistence and rank results for terminal bands do not pin the moving middle.

### Exact comparison correction for the true integer triangle

Write x_t for the true integer row and M_t(j)=min(x_t(j),x_t(j+1)). Then x_(t+1)=A x_t−2 M_t with A=1+S, hence

    x_d=A^d g−2 sum_(t=0)^(d−1) A^(d−1−t) M_t.

At dyadic d the mod-4 read is therefore g+S^d g+2 S^(d/2)g minus the parity image of the marked minimum tape multiplied by 2. The midpoint is the only new *input* read at this precision; the other necessary datum is the cumulative marked comparison correction. The formula is an exact reduction, not a way to infer that correction from Rule 90. On the same 16,384 actual gaps at d=4096, the full integer row is binary, but disagrees mod 4 with the additive lift in 6,232 of 12,288 windows. This is distinct from the 7,200 disagreements between the two additive lifts. The terminal phase/rank refinements and the recent almost-all route-cost results do not bridge this marked comparison on every moving-origin path.

[Standalone subset, cyclic, and prime parity replay](https://github.com/eliottcassidy2000/math/blob/f93c36818959872a14cd3192255296f12dbc087e/research/fermat_rule90_prime_tape_strong_hamilton_and_dyadic_frobenius_20261214.js).
