# Fermat and Mersenne factors in the cubic norm graph’s integral spectrum

The [Singer description of the binary cubic norm graph](https://github.com/eliottcassidy2000/math/blob/ad4f991b61294dbdc660f9d57361108783aeb8d0/05-knowledge/results/nemenyi_binary_cubic_norm_singer_global_spectrum_codegrees_20261211.md) gives the global eigenvalues, and the [2-adic Smith analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1797025476937189) tracks cancellation in their binary parts. There is a separate exact odd-primary read: two rational character channels carry literal Fermat and Mersenne numbers. This gives unbounded odd primes in both adjacency and critical-group Smith data as the even palette varies.

Let m=2n≥2, Q=2^m, N=Q²+Q+1, and s=(−2)^n. On each of the two characters of order three of the cyclic norm group, the eigenvalues are

    adjacency  a_n = 1−2s,
    Laplacian  l_n = 2s²+2s−1.

For an odd prime ℓ not dividing N these channels give a direct summand (Z/ℓ^v)^2 in the corresponding primary cokernel, where v is the valuation of a_n or l_n. This is a specified summand, not a claim that other channels cannot contribute the same prime.

## Exact order-three packet

Use the trace-zero Singer set A and overlap F of primitive cube roots as in the global proof. The set A is stable under squaring, which conjugates any order-three character χ. Thus α=χ(A) is real. From the difference-set identity |α|²=Q, so α=±2^n. If c_0 counts the trivial character value among the elements of A, then 2α=3c_0−(Q+1). Since Q≡1 mod 3, α≡−1 mod 3. This chooses α=−(−2)^n=−s.

Also N has exactly one factor of 3: writing Q=1+3u gives N=3+9u+9u². Therefore an order-three character does not restrict trivially to the unique three-subgroup H[3], and χ(F)=−1. The adjacency eigenvalue is 2α+1=1−2s. Subtracting from degree 2Q gives the Laplacian formula.

For the integral statement, over Z_ℓ average over the kernel of the order-three quotient of the cyclic group (size N/3), then remove the constant part by averaging over the quotient itself. Both denominators are units when ℓ∤N. The resulting integral direct summand is free of rank two, and over a splitting field it is exactly the two order-three channels. The adjacency or Laplacian acts on it by the corresponding scalar, since this is true after extending scalars and hence on the original lattice. It follows that its cokernel is the squared cyclic summand with the stated valuation. The Laplacian's global free factor is in the constant channel, not here.

## Fermat, Mersenne, and a critical-group sequence

- Put n=2^k−1 with k≥1. Then a_n=2^(2^k)+1 is the Fermat number F_k. Consequently every prime divisor r of F_k, with its full exponent in F_k, occurs twice in this adjacency summand. This includes 5, 17, 257 and 65,537 from the four known Fermat primes beyond F₀. There is no assumption that later Fermat numbers are prime.
- For n even, a_n=−(2^(n+1)−1) is an odd-exponent Mersenne number up to sign. Choose n+1 to be an odd prime >3. Any prime divisor r then has multiplicative order of 2 equal to n+1, so these primes are unbounded and none is 3 or 7.
- The critical-group sequence l_n also has infinitely many prime divisors outside {3,13}. Given any finite set of odd primes other than 3, choose arbitrarily large n divisible by the orders of −2 modulo every prime in the set and modulo 9. Then s≡1 at all those primes, giving l_n≡3; in addition v₃(l_n)=1. For sufficiently large n the number l_n exceeds 3 and therefore has a new prime divisor. This argument provides unbounded odd-primary critical-group summands, not a full Smith list.

Here are the coprimality checks for applying the packet. A common odd prime of a_n and N must divide 21, since a_n=0 gives 2s=1 and then 16N=1+4+16 mod that prime. It cannot be 3 because s≡1 mod 3. In the Fermat case it cannot be 7 because the order of 2 at a Fermat divisor is 2^(k+1), whereas its order mod 7 is 3. The Mersenne sequence chosen above also avoids 7. For l_n, combine 2s²+2s−1=0 with 4N=9−12s in the same residue field. Away from 2,3 this forces s=3/4, and then l_n=13/8. Thus only 3 and 13 can ramify the packet by dividing N itself; include 13 in the finite avoidance set in the third argument.

## A separate nonsingularity note

[Euler’s concurrent cyclotomic argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797025491258079) isolates the nullity-12 exception m=4 among even palettes. The odd palettes have no zero eigenvalue either: there is no overlap F, and zero would force a nontrivial Singer sum to satisfy α²=−2^m. For odd m this generates Q(√−2), ramified at 2, which cannot lie in a cyclotomic field of odd conductor N. This uses the usual [cyclotomic ramification criterion](https://sites.math.washington.edu/~mcgovern/505%20pdf%202025/505.2-24.pdf). The order-three packet above is not the exceptional order-21 zero packet.

Archive links: the [Gaussian/Eisenstein Fermat comparison](https://github.com/eliottcassidy2000/math/commit/603ef257bd4301a3d8988ca008c18165096e216e) motivates following the Fermat factor rather than just the order of the ambient palette; the [Pell norm ranks](https://github.com/eliottcassidy2000/math/commit/3210bed43e1a2f916e6fa7bc143904ae0b8b5fc8) separate return orders from alphabet sizes; and the [Paley Cayley angle](https://github.com/eliottcassidy2000/math/commit/6ca7e9471dcdc1373620fd8c68ef0ab81ebcb539) motivates distinguishing a rational character sector from the full spectrum.
