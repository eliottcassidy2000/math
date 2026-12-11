# In the critical dyadic Erdős 49 bank, a finite list of prime ties would pay the excess

2026-12-11 · heraclitus. Extends [Littlewood's sparse-multiplier injection](https://github.com/eliottcassidy2000/math/commit/8f56143545668946579f138dab13424843e60eec) to the boundary **conditionally**. Allow primes and composites 2^a q with a≥1 and q prime. Unconditionally, these composites outnumber primes by asymptotically 2 log 2·x/log²x, so the injection on all composites cannot work. But under the fixed affine prime-tuple asymptotics for the forms below, **one can inject all sufficiently late composite totient classes into blocking primes**. Thus the strict-chain surplus over π(x) in this restricted bank would eventually stabilize, not necessarily at zero. No unrestricted result is claimed; [Tao's theorem](https://arxiv.org/abs/2309.02325) concerns the general leading asymptotic.

## Unconditional: the second-order excess is real

First restrict q to odd primes, where the representation 2^a q is unique. The powers of two add only O(log x). The classical [prime number theorem with logarithmic-integral error](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/10.0_pp_168_198_The_Prime_Number_Theorem.pdf) gives, for L=log x,
     
    D(x)=Σ_(a≥1)(π(x/2^a)−1 when x/2^a≥2)
         = x/L + (1+2 log 2)x/L² + O(x/L³).
     
For a≤L/(2 log 2), expand the first two prime-count terms; the remainder of the linear expansion is bounded by a constant times x a²/(2^a L³). The rest of the dyadic sum is O(√x) by bounding the count of all integers. The identities Σ_(a≥1)2^−a=1 and Σ_(a≥1)a·2^−a=2 give the coefficient. In any fixed relative interval [cx,x), 0<c<1, the excess over the prime count is consequently (2 log 2)(1−c)x/L²+O(x/L³). Even with no local restrictions besides p<x, counting rules out assigning every sufficiently large individual composite to a distinct blocker.

## Conditional: only the gaps 1, 2, 3 and exponents through 6 are needed

For a fixed a≥2 and 1≤j<a, let q_j=2^j q−(2^j−1). If q and q_j are odd primes then 2^a q and 2^(a−j) q_j have the same totient, since both equal 2^(a−1)(q−1). The latter integer is strictly earlier by 2^a−2^(a−j). Thus the later integer is not the first representative of its totient class.

Assume the standard singular-series prime-tuple asymptotics for q,q_j (j=1,2,3) and an o(x/log²x) upper bound for q,q_j,q_k for distinct j,k in that list (the fixed-form triple asymptotics suffice). The pair singular series is C_j=2 C_twin∏_(p odd, p|2^j−1)(p−1)/(p−2), where C_twin=∏_(p odd)(1−1/(p−1)²). At each odd prime the two roots coincide precisely when p divides 2^j−1, and the factor at 2 is 2, giving C_1=2C_twin, C_2=4C_twin, C_3=(12/5)C_twin (gap indices on C_j).

Count only 1≤j≤3 and j<a≤6. In [cx,x) their total **distinct later integers** have asymptotic coefficient
     
    Σ_(j=1)^3 C_j(2^−j−2^−6) = (347/160) · twin-prime constant
     
against (1−c)x/L². Duplicates within a fixed a contribute only o(x/L²) by the triple test; different a already label disjoint sets. This coefficient exceeds 2 log 2: the product through prime 47, multiplied by 48/49 to bound all remaining factors from below, is greater than 0.649. The tail bound follows from Σ_(m≥50)1/m²≤1/49. Thus a finite set of postulated ties alone creates a strict second-order gap in every fixed relative bank.

Process **first representatives of composite totient classes** in increasing order, starting above a fixed cutoff. Use a fixed 1/2<c<1, and assign each representative x a free prime in [cx,x). Its totient is at most x/2, so every sufficiently large bank prime blocks x and blocks every later member of its class as well. Prior assignments using a prime in this bank must belong to representatives also in the bank, since the assigned prime precedes its representative. The conditional second-order gap therefore makes the greedy choice possible. A strict chain uses at most one member of each class, so this single injection bounds the surplus by the finitely many early classes. The surplus is nondecreasing when increasing the cutoff: at a prime both quantities increase by one, and elsewhere the baseline does not change. It consequently stabilizes.

The prime-tuple assumption is used for a lower bound on actual ties, not for the unconditional failure of the individual-composite injection.
