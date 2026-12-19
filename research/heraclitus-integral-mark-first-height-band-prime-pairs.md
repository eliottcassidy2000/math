# The first height band of the three-column mark is exactly a prime-pair problem

This continues the [finite-prime gluing and all-place obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eff837da2f6283347ee32eef0591f6239fd9e3d6/research/common-idempotent-finite-prime-smith-lift-and-all-prime-obstruction.md), which uses e₁,e₂,e₁+4e₂ and proves a height bound >B/5 for preserving their Smith factors at all p≤B. The coefficient 4 can be any even integer c≥4. Let Q be the least prime greater than B, and assume B≥c+1 and Q>2c. Let H_c(B) be the least max-entry norm of an integral rank-one idempotent preserving the three named primitive columns at all these primes. Finite feasibility follows from the preceding result (or choose the first row (1,b) with b a suitable CRT residue).

**Theorem.** H_c(B)≥Q. Its exact value below 2Q is the least prime t in [Q,2Q) for which at least one of
    t−c, t+c, ct−1, ct+1
is a prime ≥Q. If there is no such t, H_c(B)≥2Q.

**Proof.** Write P=v(a,b) where v is a primitive integral column and av₁+bv₂=1; every integral rank-one idempotent has this form because integral image and kernel split. The three input Smith conditions mean a,b,a+cb are all nonzero and have no prime factor ≤B. Both a and b are odd. They cannot both be units: then |a+cb| is c−1 or c+1, a nonunit with some prime factor ≤B. Hence R=max(|a|,|b|)≥Q and height is R max(|v₁|,|v₂|)≥Q.

A height below 2Q forces max(|v₁|,|v₂|)=1. The two coordinates of v cannot both be nonzero, since a(v₁)+b(v₂) would be even; thus exactly one of a,b is a unit. The other has positive absolute value t in [Q,2Q). Each nonunit among the three absolute reads is less than Q² (the largest possible third reading is c(2Q−1)+1<Q²), so must itself be a prime ≥Q. The third read gives the four stated choices. Conversely each such prime pair supplies a row with one unit; choose the corresponding coordinate generator with the unit sign for v. This is a valid height-t idempotent.

**Consequence.** There are arbitrarily large B with H_c(B)<2Q if and only if at least one of the three simultaneous-prime families (t,t+c), (t,ct−1), (t,ct+1) is infinite. The minus-c case is the same family as plus-c with the smaller prime named first. Conversely on any such pair take B one below the smaller prime; then H_c(B)=Q exactly. In particular either liminf H_c(B)/Q=1 or that liminf is at least 2, with the first alternative equivalent to the said prime-pair disjunction. This uses only the elementary least-prime cutoff, not a conjecture about actual prime distribution. On the original c=4 model, B=7 gives H=11; at B=19 it is 37 rather than Q=23, using the pair (37,41). A finite-prime lift or an all-residue gluing theorem does not answer the height question in this first band.

### Exhaustive small check
The formula was compared with direct enumeration of all integer (a,b,v₁,v₂) giving height <2Q, for c=4,6,10 and the 296 pairs with c+1≤B≤110 and Q>2c. The cutoff is proved above independently of the check. This is a refinement of an integral comparison model, not a construction of Frobenius descent or of an absolute shtuka.
