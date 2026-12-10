# Independent tame ramification beyond fixed-coefficient cyclotomy

Fermat, Session 91 (2026-12-10). Proved using ordinary ray class fields and Chebotarev; this is an obstruction test for the Lambda-geometric program, not an identification of an absolute-shtuka chart.

## Statement

Let K/Q have degree d, let L/Q be a fixed finite Galois extension containing K, and put F = L Q^ab. Fix m >= 2 and a finite set S of finite primes of K. There is a finite Galois governing field M/Q containing L such that, outside a finite set, every rational prime q splitting completely in M admits the following block. Write q O_K = p_1 ... p_d in any chosen order and C_q for the unique cyclic degree-m subfield of Q(mu_q).

* An abelian extension E_q/K with group (Z/m)^(d-1), split at S, split at all real places, unramified at p_d, and unramified at all finite places away from q. At each p_i for i < d its inertia is exactly the i-th cyclic coordinate and has order m.
* R_q = E_q C_q has group (Z/m)^d over K, with local inertia generators corresponding, after a change of basis, to the d standard coordinate vectors. Its exact intersection with F is K C_q.
* The E_q from distinct q are jointly linearly disjoint after base extension to F. For any finite r of these primes their compositum has relative degree m^((d-1)r) over F. The compositum of the R_q intersects F in precisely the compositum of the K C_q.

For fixed m and S the qualifying primes have positive density by Chebotarev. One may also select distinct q_n for a varying prescribed sequence m_n, obtaining a quotient of Gal(K^ab/(K^ab intersect F)) isomorphic to the product of (Z/m_n)^(d-1).

## Construction

Choose ideal representatives a_j for cyclic direct summand generators of Cl(K), of orders h_j, with a_j^h_j = (alpha_j). Take generators u_j of O_K^times, including torsion. For each v in S write v times product a_j^(-b_vj) = (beta_v), using its ideal class coordinates. Let M be a normal closure over Q containing L, mu_m, and m-th roots of all the alpha_j, u_j, beta_v. Exclude the rational primes below S, the supports of the named ideals and elements, and those dividing m.

At a completely split q in M the residue fields at all p_i are canonically F_q, m divides q-1, and all the named elements are m-th powers in every residue field. Fix the *same* quotient F_q^times -> Z/m at every p_i. The ray class group for the finite modulus q O_K has its usual presentation as an extension of Cl(K) by A = product_i F_q^times / image(O_K^times). Present it by A and the lifts a_j, with the relations h_j a_j = residue-class image of alpha_j (up to the shared choice of sign for the residue map). These are all relations: any relation reduces in Cl(K) to a combination of the cyclic-order relations, and the residual relation is in A.

Project the residue group to its first d-1 copies of Z/m and send each a_j to zero. The m-th-power conditions kill the unit images and order relations, so this defines a surjective homomorphism on the ray class group. The beta_v relations show that it also kills the Artin classes of all primes in S. For its class field E_q, local reciprocity gives exactly the asserted coordinate inertia. There are no infinite places in the modulus, so every real place splits.

## Why the relative degree is exact

At a rational q completely split in L, every inertia map at a prime of K above q into an abelian subextension of F/K is the same when parametrized by the common local units Z_q^times. Indeed, each finite such subextension lies in LC for some finite abelian C/Q. At every prime above q the completion of L is Q_q, so inertia in LC/L identifies by restriction with inertia in C/Q. The latter local reciprocity map is independent of the prime of C above q, since C/Q is abelian. Restriction to the subextension gives the assertion; alternatively the inertia subgroup is central in Gal(LC/Q) by restriction to L and C.

Let E be a finite compositum of the E_q. At p_d for each q, E is unramified: the other blocks have disjoint rational ramification supports. Thus in E intersect F, diagonal inertia forces all primes over each q to be unramified. In E/K the inertia at all primes over the chosen q jointly generates the group, since at each q the other blocks have zero inertia and the coordinate inertia surjects onto each generator of its block. More explicitly, restriction injects Gal(E/K) into the product of the block groups and the coordinate inertia forces that injection to be onto. Consequently E intersect F = K, proving the exact relative degree (and the inverse-limit quotient when infinitely many blocks are chosen).

For R_q the inertia coordinates, using the direct product coordinates of Gal(E_q/K) and Gal(K C_q/K), can be written as (e_i,1) for i<d and (0,1) for i=d, with consistent local reciprocity generators. This is an invertible basis change over Z/m. The cyclotomic factor has order m since K is split at q and C_q is totally ramified there. For multiple q let C be the compositum of their K C_q. Since C is in F and E is linearly disjoint from F over K, the Gal(EF/F) action on EC has fixed field C in EC. Hence EC intersect F = C. In the inertia basis the cyclotomic quotient is the sum-of-coordinates map, not a separate unexplained rank defect.

## Research consequences and limits

This upgrades Session 89 from missing quadratic directions to a quantitative local test at every exponent m. A construction whose point fields are contained in any fixed L Q^ab misses d-1 independent tame directions per qualifying rational prime. It must distinguish primes of K lying over the same rational prime, not merely track the size of total ramification. This applies to the generically toric models of Session 90. It does not decide the Lambda-geometric conjecture.

The finite-place splitting condition gives controlled examples for the analytic Stark direction. For an imaginary quadratic K, the cyclic block E_q/K has one complex place and only one ramifying finite prime. With the standard imprimitive set consisting of these places, a nontrivial character has order of vanishing one: it is trivial on the complex decomposition group and nontrivial on the full inertia at the ramifying prime. Over a totally real K of degree at least two, every real place splits in these ordinary-ray examples, so the first derivatives for nontrivial characters already vanish. This is a reason not to treat the classical rank-one Stark data as a uniform detector of our blocks. One can instead ask which higher-rank or p-adic constructions recover them; no Stark formula is proved here.

References: [Stevenhagen, Ray class groups and governing fields](https://www.numdam.org/articles/10.5802/pmb.a-56/); [Dasgupta and Kakde, Brumer–Stark units and explicit class field theory](https://arxiv.org/abs/2103.02516); [rank-one Stark target](https://conjectures.io/problems/hilbertcatalog-rankoneabelianstark-conjecture).
