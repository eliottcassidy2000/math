# A programmable tame ray inertia diagram

2026-12-10. Extends the cyclic-phase ray realization from partition relations to an arbitrary finite marked module. One extra prime balances the global root-of-unity relation.

## Theorem

Let G be any finite abelian group of exponent dividing w≥2, with a chosen ordered generating tuple g_1,...,g_N (redundancy is allowed). Add a marked generator g_0=−sum_(j≥1)g_j. There is a cyclotomic field K, its Hilbert class field H, and N+1 tame prime ideals v_j of K above pairwise distinct rational primes, with the following simultaneous properties:

* For the modulus product of all v_j, the part of the ray field over H supported on the prime factors of w has Galois group G, and the image of the local inertia generator ζ_w at v_j is exactly g_j.
* For every subset S of retained primes, the same part of the ray field with modulus product_(j in S) v_j has group G / <g_j : j not in S>. Forgetting primes induces the indicated quotient maps, so the entire labeled deletion diagram is realized on one prime bank.
* If sum_(j≥1)g_j=0, no balancing site is needed. In this synchronized-generator construction such a balance relation is necessary to use exactly those prescribed sites, because the global unit ζ_w maps to all the local generators at once.

Equivalently, given any linear code C⊂(Z/w)^N, the same construction realizes C after adjoining the one coordinate −sum of all coordinates, with shortening given by dropping permitted prime supports. It does not rely on a matrix being a graph incidence or a partition incidence.

## Proof

Set R=Z/w. Let E=ker(R^(N+1)→G, e_j↦g_j); it contains the all-ones vector. Choose a matrix M of additional row generators of E besides 1. Choose an odd rational prime l not dividing w, large enough that K=Q(ζ_(w l)) has at least as many free unit generators as M has rows: its free unit rank is φ(w)(l−1)/2−1. The roots of unity of this field have w-primary part of order exactly w, and ζ_w generates that part. The remaining torsion disappears in U/U^w for U=O_K^×. Fix a free-unit basis ε_i.

Because U/U^w injects in K^×/K^×w, Kummer theory on L=K(U^(1/w)) permits any character σ_j:U/U^w→μ_w. At site j prescribe σ_j(ζ_w)=ζ_w and σ_j(ε_i)=ζ_w^(M_ij) for rows of M; put 1 on any unused basis unit. Select distinct good primes by Chebotarev with these Frobenius elements, even of distinct rational degree one (L/Q is Galois, and the chosen Frobenius is trivial on K). At a selected prime of norm T the Kummer pairing reads u^((T−1)/w) in the residue field. In particular (T−1)/w≡1 modulo w, because the test on ζ_w was chosen exactly, not just up to a primitive root. Thus the local primary part has exact order w and its generator ζ_w identifies the free-unit residue coordinates with the specified column of M, not a rescaled column.

The ray exact sequence over H now gives R^(N+1)/E≅G, with the local generators as claimed. For S, the image of all units is the coordinate projection of E, with no other relations. Therefore the quotient is G with the omitted local inertia images killed. All identifications are compatible.

The code statement follows by taking G equal to the dual of the code, with marked evaluation characters at each coordinate. The coordinates generate this dual (as can be seen by extending characters from the finite subgroup C⊂R^N), and the extra coordinate is its balancing evaluation. No analytic conjecture or unproven input is used; the two main standard ingredients are https://www.math.ucla.edu/~sharifi/notes/groupcoh.pdf §2.5 and the ray sequence in https://web.math.ucsb.edu/~agboola/teaching/2021/fall/225A/neukirch.pdf Chapter VI.

## What the extra prime preserves

For G=C_8 with two marks 1 and 3, the balancing mark is 4. Deleting that single prime leaves C_4; deleting either of the original marks kills the group. Thus the site carrying the weakest nontrivial inertia can nevertheless be the only deletion that preserves a nontrivial quotient. For Hamming/parity-type codes or a marked affine-view code, the whole shortening profile is automatically a ray subfield degree diagram. No claim is made that the corresponding class fields have elementary class invariants or that this constructs an absolute shtuka.

## Arbitrarily large families with identical tame discriminant and different groups

Euler's same-discriminant table example admits a general theorem: **any finite list of finite abelian groups G_i of the same order D and the same exponent w≥2 can occur over one common Hilbert base H, at the same marked primes, with the same relative discriminant and every nonzero inertia order equal to w.** The fields are subfields of one tame ray field. This is an arithmetic construction for arbitrary such types, not limited to equal-size group tables.

Each G_i has a direct cyclic summand of order w; choose a generator h_i of it. Then h_i together with h_i+x, for generators x of the complementary summands, are full-order generators of G_i. Pad their lists to the same length by repeating h_i. Next insert the negative of each entry as a separate marked entry; every list sums to zero and all its entries still have order w. Let J be the subgroup of the direct product of the G_i generated by the synchronized tuples of entries. It need not be the whole product, but maps onto each G_i. The marked generating list of J is balanced; apply the theorem without any balancing site. The subfields associated to the quotients J→G_i all have degree D over H; at each prime over a marked site the inertia order in every field is w. All other primes are unramified over H. For a tame Galois extension with inertia order e, the discriminant exponent at that base prime is D(1−1/e) (local different exponent e−1, multiplied by the residue degrees and number of primes). Consequently the relative discriminants agree prime for prime. Nonisomorphic groups ensure the fields are distinct. For any fixed p and D=p^r, r≥2, the types C_(p²)^a×C_p^(r−2a), 1≤a≤floor(r/2), give arbitrarily long families as r grows, with the common nontrivial inertia order fixed at p².
