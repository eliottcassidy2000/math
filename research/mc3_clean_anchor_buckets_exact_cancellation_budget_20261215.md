# Exact negative cancellation in clean MC3 return buckets

[Hadamard’s one marked return](https://github.com/eliottcassidy2000/math/commit/3ca78e4e2f189f26106eb2678a7ea07628854714) proves a compactness criterion for signed MC3 descent and a lower bound on the cancellation cost of the hidden-ghost example. Here we identify exactly which bucket vectors can occur in **complete finite lifts**, then attain the lower bound on a class of all-depth obstruction examples.

## Clean-bucket projection of the common kernel

Use integer completed necklaces with basis C_d, and F_a C_d=gcd(a,d) C_(d/gcd(a,d)). Fix a finite coherent, integrally liftable bank with distinguished anchor a and other anchors A, each coprime to a. A bucket j of F_a is called clean if j is coprime to every member of A. Let P be the product of distinct primes q for which at least one other anchor is a positive power of q. Composite anchors with at least two prime divisors add no term to P.

Fix one integral lift x0. For every clean j, the set of realizable source vectors in its bucket is exactly
    (x0 restricted to bucket j) + P ker(w_j: Z^(bucket j) → Z)
where w_j sums the coordinates with weights gcd(a,d). Moreover the choices at **all clean buckets are independent** in this projection; an actual full lift realizes every such choice simultaneously. This is a description of the projection, not independence of contaminated buckets or a global positivity claim.

Necessity: each source length d in a clean bucket divides a j. If q^f is another anchor, then q does not divide d. The coefficient at d in the q^f return is the coefficient at d in the input plus multiples of q from source d q^i, so changing the full common lift changes the coefficient at d by a multiple of q. The anchor equation itself enforces the row kernel. Repeat for every q counted in P.

Sufficiency: for each q counted in P, the signed cycle element q C_1-C_q is killed by every return at a positive power of q. If an extra anchor b has two or more distinct prime factors, choose two of them p,q and integers L,M with L p+M q=1. Then L(p C_1-C_p)+M(q C_1-C_q) is killed by F_b and has first coefficient 1. Multiply these elements over the distinct required prime-power groups and the composite anchors, ignoring redundant factors. The resulting finite necklace K is killed by all other returns, has first coefficient P, and every nontrivial length in its support has a prime dividing an outside anchor. Cycle multiplication is C_e C_d=gcd(e,d)C_lcm(e,d); hence nontrivial terms of K cannot create a clean length. For all chosen clean buckets at once, concatenate their desired divided-by-P row-kernel corrections as h; set all other coefficients of h to zero. Then F_a h=0, and adding K h preserves every full return and has exactly the chosen clean corrections. This works in the completion since products have finitely many input divisors at each fixed length.

## Exact minimum for two-source buckets

If a=p is prime and p does not divide a clean j, write b for the fixed output multiplicity at j. The input has two coordinates x at j and y at p j, with x+p y=b. Let c=x0_j. The allowed x form c+pP Z, even after enforcing the entire finite bank. Weighted negative mass is
    (-x)_+ + (x-b)_+ = (-b)_+ + dist(x,[min(0,b),max(0,b)]).
Thus its exact minimum is (-b)_+ plus the distance from the interval to c+pP Z. The theorem realizes these minima simultaneously on all clean two-source buckets. If p divides j, there is just one source, hence no choice. For arbitrary distinguished a the same theorem is an exact finite-dimensional integer optimization per clean bucket.

## Sharp divergent cost at every prime-power depth

Use the Euler/Kaczynski hidden first-ghost construction, with first component -1/2 at odd primes and 0 at 2; define all later ghosts by least nonnegative CRT representatives. For every odd prime p and every k>=1, G(p^k)=b=(p-1)/2: the first step picks that residue mod p, and each higher pure-power step copies it. Take any finite set of distinct odd primes q with one return at a positive power of each, distinguished p among them at arbitrary depth e>=1, and P the product of the others. All reports are separately ordinary and integrally liftable by the same profinite criterion and finite LCM projectors. The fixed-point bucket of F_(p^e) has source lengths 1,p,...,p^e and weights those lengths.

Every integral full lift satisfies x_1≡-1/2 mod pP, by reading the first visible p/q prime ray successor. Since the whole bucket reports b, its weighted negative mass is at least max(0,-x_1,x_1-b). The best value of this lower bound is p(P-1)/2, at x_1=(pP-1)/2. It is **attained**, with x_p=(1-P)/2 and all higher pure-p multiplicities zero. The vector gives the correct weighted total b. To see that it really extends to the full finite bank, for every outside prime q the visible q-ray through p^k, for k>=1, forces G(p^k)≡b mod q. Subtract consecutive pure-p ghosts to recover the input residues: x_1≡-1/2, x_p≡1/2, and x_(p^k)≡0 for 2<=k<=e. These match the exhibited vector mod P. Apply the full projection theorem. In particular this exact finite budget is independent of the chosen positive depths.

## Source scope

The [released M56484 height inputs](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L101) charge named input polynomial coefficients before the null-space step. The [common shear chart](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md) and [Frobenius parity docket](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/frobenius-seam-parity-obstruction.md) likewise separate an integral move lattice from the pivot ranks it preserves. Our exact repair uses the specific multiplicative kernel of the cycle semiring; it does not infer an analogous repair or a uniform height bound for the released powered-head maps. This is signed descent, not positive cycle division or polynomial hierarchy noncollapse.
