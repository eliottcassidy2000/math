# Cubic staircases, the F=U+S atlas, and two different kinds of contact

Fix a modulus n≥2 and indices 1,…,n−1. Let C be the cubic floor sum, B the double product floor sum, and I the inverse-cubic sum up to K=(n−1)(n−2), as in the question. Write Z_c for the number of k with n|k³ and Z_b for the number of ordered (i,j) with n|ij. The composite extension keeps the *same* three base polynomials and inserts just two corrections:

    C = (n−2)(n−1)(n+1)/4 + Z_c/2
    B = (n−2)(n−1)^2/4     + Z_b/2
    I = (3n−5)(n−2)(n−1)/4 + Z_c/2

In particular I−C=(n−1)(n−2)(n−3)/2 for every n, including n=2, even when both individual answers move. Any half-unit correction is combined with the base polynomial before taking the integer count.

## Why all three corrections are exact

For C reflect k→n−k, whose residue is −k³ mod n. For B reflect i→n−i with j fixed. In either case the paired remainders sum to n off the zero contacts and to 0 on them; this argument includes fixed inputs. Subtract their total from the sum of the unfloored quantities. This gives the first two formulas using the ordinary sums of integers and cubes.

For I, transpose the staircase: the number of k from 1 to K with k n≥j³ is K+1−ceil(j³/n) for j=1,…,n−1. Indeed (n−1)³/n=K+1−1/n, so at j=n−1 that count is zero. Thus C+I=(n−1)K+Z_c. The two staircases share the same contacts, counted in both. Substituting C gives the third formula.

In fact for any exponent h≥1 one can take K_h=ceil((n−1)^h/n)−1 and repeat the transposition. Write Z_h(n)=#{1≤k<n:n|k^h}. Then the forward and inverse sums add to (n−1)K_h+Z_h(n). On a labeled exponent box n=∏ℓ^e the contacts are the upper block whose coordinates are ≥ceil(e/h). Hence Z_h+1=n/∏ℓ^ceil(e/h), counting k=0 as the added contact. This extends the contact law without knowing how nonzero residues are distributed; no permutation assumption for cubes.

## Make the old divisor identity a lift between two multiplication-table bundles

The [September divisor-braid atlas](../05-knowledge/results/arithmetic_braids_20260917_divisors.md) and [October trijection](../05-knowledge/results/trijection_reset_20261020/arithmetic.md) count proper divisors F, squarefree proper divisors S, and proper prime divisors U. The only profiles with F=S+U are p, p³, p²qr, with distinct primes in the last. This is a tagged union, not a partition into primes and squarefree divisors.

A table row i has label d=gcd(i,n). Its row bundle L_d is canonically the unit residues mod n/d, via i=d*u. Its nonzero-index zero columns are j=(n/d)*v with 1≤v<d, so the full board contact count is

    Z_b = sum_{d|n, d<n} phi(n/d)(d−1).

Meanwhile tag the cell (i,i² mod n), permitting column 0; the marked cell is zero iff n|i³. This gives a single cubic section of the *extended* board. It is invariant under the sign flip on rows, since (−i)²=i². It can land at column 0, so one must not literally identify it with a subset of the original interior zero cells. At the divisor level its contact predicate is n|d³.

The old marked-copy map on a p²qr page sends ℓ→p*lcm(p,ℓ), so p,q,r go to p²,p²q,p²r respectively. On a p³ page p→p²; on a prime page there are no proper divisor bundles. These maps send d to a multiple d'. Now lift by reducing units mod n/d to units mod n/d'. Reduction is surjective (choose units independently at primes that disappear). The exact fiber sizes are:

    p³:     (p)
    p²qr:   (p, p(p−1), p(p−1)) in order p,q,r.

So the base F=S+U matching has a canonical, but generally non-bijective, lift to the actual rows. The arc between the labeled base divisor and its marked copy remembers which prime-adic digit or pair of digits was erased.

The cubic contact tags separate this lift sharply:

- On p³ both proper divisor bundles p,p² are cubic contacts: the arrow starts and ends inside the contact region. The contact count is p²−1. At exponent 2 only the bundle p² passes, so the 2→3 jump contributes exactly p(p−1) rows.
- On p²qr the only proper cubic-contact label is pqr. It is already squarefree; none of the three marked nonsquarefree targets is a contact. The contact count is p−1. The same contact set already occurs at exponent 2.
- On p the contact count is zero, as are the interior multiplication contacts.

In the 3–4–3 partitions recorded in the October trijection, swapping p² and pqr changes the squarefree/composite split into the rank split. The cubic section detects this precise exchange: p² misses q and r, whereas pqr meets every required coordinate. Thus the repeated-prime direction controls the *bundle reduction* but the support directions control *cubic contact*. For example n=27 gives (Z_c,Z_b)=(8,28), and n=60 gives (Z_c,Z_b)=(1,241). These counts concern fixed figurate/tournament table observables; no inference about other open problems is implied.

Independent direct integer loops checked all three corrected identities for n=2,…,250. For the inverse sum the loop advances an integer root h only when (h+1)^3≤k n.
