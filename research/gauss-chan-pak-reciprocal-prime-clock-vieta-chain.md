# Reciprocal prime-clock links live on one Vieta chain

This extends [Neményi's shared-index CRT ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/a58606866906c5059dc7bf96f283fbd2d4dbfb5a/concepts/period-vs-cokernel/shared-index-digit-clock-joins.md). Write F(x)=x²+x+1. A prime p can feed its lift digit into the base-period modulus at q only if p divides F(q). Ask when the two directions are both possible. The answer gives a different CRT shape than the ordinary one-way bridges at 31–67.

**Theorem.** Distinct primes p,q>3 with p|F(q) and q|F(p) occur among adjacent terms of a single chain
```
x_0=x_1=1,   x_(n+2)=5 x_(n+1)−x_n−1,
1,1,3,13,61,291,1393,6673,31971,…
```
Every adjacent pair of distinct prime terms gives those divisibilities, and both are exact to exponent one. There are at most O(log X) candidate pairs below X. If both primes are irreducible for the tribonacci polynomial x³−x²−x−1, their adjacent index n is 0 mod 12; in that case the short base ceilings L_p=F(p)/3 and L_q=F(q)/3 are coprime. The common modulus of the lifted *ceilings* is then exactly
```
gcd(L_p p^(k−1), L_q q^(l−1)) = p^[k≥2] q^[l≥2].
```
It is also the gcd of actual periods if they attain those ceilings. This neither asserts the existence of an irreducible reciprocal pair nor rules out larger directed cycles or one-way links.

## Vieta descent

The mutual divisibilities imply that (p²+q²+p+q+1)/(pq) is an integer K. More generally suppose positive x≤y solve x²+y²+x+y+1=Kxy. If x=y then x|1. If y>x>1, the second root in y is y'=Kx−1−y=F(x)/y, a positive integer below x: use y≥x+1 to get y'≤x+1/(x+1), and equality would force x|1. At x=1 we get y|3 and K=5. Reverse the descent: the unique ascending chain starts from (1,1), then (1,3), and has the displayed recurrence. Each successive larger term is at least triple the previous one, giving the logarithmic bound.

For p<q adjacent, F(p)=q x_(n−1) with x_(n−1)<q; hence v_q(F(p))=1. And F(q)=p x_(n+2). If p divides x_(n+2), then 5q≡1 mod p. But q³≡1 mod p, so p divides 125−1=124. The only possibility above 3 is 31, which is not in the chain (13<31<61). Thus v_p(F(q))=1.

## Discriminant and shared base modulus

Every such prime above 3 is 1 mod 3, since the opposite prime has multiplicative order three modulo it. The chain mod 3 has period (1,1,0), so n≡0 mod 3 is necessary. The tribonacci discriminant is −44; an irreducible cubic at an odd unramified prime has square discriminant since Frobenius is a 3-cycle. Quadratic reciprocity gives (−44/p)=(p/11). The chain modulo 11 repeats
```
1,1,3,2,6,5,7,7,5,6,2,3.
```
Both entries are quadratic residues only at n≡0,1,11 mod 12, and the mod-3 condition leaves n≡0 mod 12.

If an odd prime power r^e with r≠3 divides both F(p) and F(q), p and q are nontrivial cubic roots of unity modulo r^e. Hensel uniqueness gives q≡p or p^−1 mod r^e. The conic equation and the two vanishing F terms imply 5pq≡−1. In the inverse case r^e|6, impossible. In the equal case cubing gives r^e|126, hence r=7 and e=1. There is no even factor, and both unnormalized quantities have exact 3-valuation one. Finally, modulo 7 the chain repeats
```
1,1,3,6,5,4,0,2,2,0,4,5,6,3.
```
Adjacency in the cubic roots {2,4} occurs only at n≡7 mod 14, incompatible with n≡0 mod 12. So the normalized base gcd is one. The lifted gcd formula follows from the two exact cross-valuations.

The lifting ceilings here come from [the forced factor of three](./chan-pak-tribonacci-cubic-norm-one-factor-three.md) and the elementary fact that multiplying a period by p at each next level suffices for a matrix scalar mod p. Note that reciprocal lift interactions and same-digit base-period intersections are structurally different: for an irreducible reciprocal pair, the base periods are independent while the lift digits may interact in both directions.
