# Exact sevenfold pairs have no simultaneous finite congruence obstruction

For every finite modulus N and every residue compatible with an odd integer, there are strong tournaments with exact Hamilton counts P and 7P where P has that residue. This applies simultaneously to any compatible finite list of moduli by CRT. The pairing is exact, not just a relation between residues. The magnitude of P is uncontrolled, so the result does not prove [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) or produce a prescribed prime.

Use the [exact pair compiler](./nemenyi-chan-pak-four-register-lock-escape-sevenfold-compiler.md): given a marked seed, P=9h+22k. The [marked quotient steering theorem](./lagrange-chan-pak-marked-tower-all-moduli.md) was originally stated for the first coordinate h. The linear form 9h+22k needs a different dyadic preparation and different handling of the primes 3 and 11.

## Dyadic preparation

Write N=2^vM with M odd and take r=max(3,v). Let c be the desired residue. Prepare a seed with primitive pair at every odd prime and h≡c/53 mod 2^v using the earlier dyadic procedure (extend the odd residue to r bits). All later macros A_x=[[1,x],[2,x]] with x a power of two at least 2^r preserve h mod 2^v. After **any** such macro, k≡2h mod 2^v, so 9h+22k≡53h≡c. If the modular steering word below is empty, append a positive identity loop modulo M, e.g. the order of one A_x in the finite matrix group; there is always at least one last high-x macro.

## Steering the linear form modulo the odd part

The same positive macros realize all elements in their finite generated group, including A=[[1,1],[2,1]], U=[[1,6],[0,1]], and L=[[1,0],[12,1]], as in the cited theorem. Factor M=3^a M' with 3 not dividing M'.

* If a>0, use a power of A first to make h=1 and k=c/22 mod 3. A is transitive on the eight nonzero vectors there. Now h is a unit mod 3^a, and powers of L change k by any multiple of 3 while retaining h. Thus they can impose k≡(c−9h)/22 mod 3^a, at the same h. This fixes the linear form also at prime powers of 3.
* On each prime-power factor of M', at least one of 9 and 22 is a unit. Prescribe a primitive target pair with the desired linear form: set h=1 and solve for k when 22 is a unit; at 11 set k=1 and solve for h. Combine the target pair by CRT.
* The U and L powers whose exponents are multiples of 3^a give all elementary shears modulo M', since 6,12,3 are units there, and act trivially modulo 3^a. The elementary shears act transitively on primitive pairs modulo M'. For a short proof, use a shear to make the first coordinate a unit by choosing its coefficient independently mod each prime (if it is zero then the second coordinate is a unit). A second shear zeros the second coordinate, and determinant-one diagonal matrices with unit entries are products of elementary shears. Apply this reduction to both the source and target pair to map one to the other.

The result is a physically constructed seed whose linear form is c modulo all of N. Applying the two exact branch words then realizes P and 7P. This closes congruence steering on the joint family while leaving the actual integer inverse problem open. In particular, checking fixed moduli cannot reveal any missing prime/sevenfold pair for this compiler; the remaining issue is coverage at bounded height, not residue compatibility.
