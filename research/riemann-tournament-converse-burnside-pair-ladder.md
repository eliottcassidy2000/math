# Pairing dominates the converse Burnside sum

This is an asymptotic sequel to the [exact tournament switching-converse cycle test](https://github.com/eliottcassidy2000/math/blob/c61ce8f43118aea1f09e3c901246f4a327f628ad/research/tournament-switching-converse-cycle-types-and-first-chiral-pair.md). Write S(n) for the number of unlabeled tournament switching classes fixed by taking converse. This is not the count of ordinary self-converse tournaments.

Let f be the number of singleton cycles and M the number of pairs of letters left after removing them. For large n, the f-sector of the Burnside sum is
```
L_f(M) * [1 + (4/3) M(M-1)(M-2) * 2^(-4M+8-2f)
            + O(M^6 2^(-9M/2))],
L_f(M) = 2^(M^2+(f-1)M+binom(f,2)-f+1[f>0])/(f! 2^M M!).
```
The leading permutation is all pairs (apart from the f singletons). The first correction replaces three pairs by a six-cycle. Replacing two pairs by a four-cycle is illegal: a surviving pair would have a different 2-adic valuation. With a singleton, a four-cycle is already forbidden without this comparison.

Thus S(2m) is asymptotic to (m+1) 2^(m^2-m)/(2^m m!), whereas S(2m+1) is asymptotic to 2^(m^2)/(2^m m!). In the even case the two-singleton sector gives m times the leading contribution of the no-singleton sector. This is a weighting result in Burnside's sum, not a statement that a uniform fixed class has that particular symmetry group.

## Proof of the error estimate

Write the even lengths as 2b_i, with sum b_i=M. Put k=#even cycles and t=M-k. The unordered-edge orbit count on even letters is
```
E_even = M + 2 sum_{i<j} gcd(b_i,b_j).
```
Its deficit from the all-pair value M² equals Mt + sum_{i<j}(b_i+b_j-2gcd(b_i,b_j)). If r counts the b_i equal to one, pairs with exactly one such part alone contribute rt, and r>=M-2t. Hence, when t<=M/4, the deficit is at least 3Mt/2. For all t it is at least Mt. Adding the singleton-to-even edge orbits loses ft more; reducing the cycle count gives back t. The ratio of the number of permutations at deficit t to the number at deficit zero is at most (2M)^(2t): every even-cycle permutation is reachable from a pairing by t successive transpositions merging two even cycles. Reverse the construction by splitting each even cycle into pairs. Count all choices of transpositions, including forbidden ones as an upper bound.

These estimates give the stated geometric error over 3<=t<=M/4; the larger t terms are 2^(-Omega(M²)). For t=2 and large M the only valid type has one b_i=3. Its E_even deficit is 4M-6, and the ratio of the cycle-type weights 1/z is (4/3) M(M-1)(M-2). Adding the ft-t adjustment proves the correction. Substitution of f=0,1,2 gives the leading formulas.

## Exact checks

Enumerating integer partitions with the cited cycle test reproduces S(8)=59, S(9)=176, S(10)=1656. Further values: S(12)=163448, S(16)=62830404232, S(20)=3664623616270099840. The relative error of the leading term alone falls from 0.10625 at n=8 to about 1.63e-7 at n=20.
