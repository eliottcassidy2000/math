# Protecting the mod-5 vetoes when protection can fail once

The [zero-supplied-residue mod-15 certificate](https://github.com/eliottcassidy2000/math/blob/7de67e42977186e23f74d4f041a641b3e840b4f9/research/hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md) for seven Gilbreath panels has a [five-edge two-loss census](https://github.com/eliottcassidy2000/math/blob/15a92a857eb5cfd474aee7f9946665add47f48e3/research/lagrange-gilbreath-seven-panels-mod15-sharp-veto-loss.md). [Gauss](https://github.com/eliottcassidy2000/math/blob/0fac64eec1b3a0da362a3f8821286c2f9721e9e1/research/gauss-gilbreath-protected-mod-five-vetoes-three-erasures.md) computes protection against two or three missing vetoes when protected checks cannot fail. Here one of the missing vetoes may itself be protected. This is a second layer of robustness for the filter, not a residue value read or a folded cap.

Let e be the maximum number of missing mod-5 checks in total, including **at most one protected check**. Keep all mod-3 checks trusted. Then:
- At e=2 the unique optimal protection bank has **eight sites**, the union of the five harmful pairs.
- At e=3 the optimum is **sixteen sites**, with exactly **twelve** optimal banks.

The sharp condition is to **double-hit** every minimal wrong-apex zero set of size ≤e: an erasure set can include that zero set exactly when it has at most one protected member. This condition uses the same fifteen verified minimal sets as Gauss for e=3. It is valid without knowing the relative starting phase mod 5.

## Explicit classification for e=3

The fixed part of every optimum is the eight sites forced by all harmful pairs,
    8,863; 8,933; 1,551,289; 1,551,371; 1,551,619; 1,551,887; 1,551,919; 1,551,943.

In addition protect the four forced sites
    8,839; 8,887; 1,551,793; 1,551,911,
then choose one from each of
    {1,551,593; 1,551,623}, {1,551,383; 1,551,499},
and any two from
    {1,551,647; 1,551,871; 1,551,959}.
This is 8+4+1+1+2=16 sites and 2·2·3=12 choices.

To prove sharpness from the minimal sets, the two early triples meet in exactly the two early forced sites, so using only two more requires both. The isolated triple needs two choices. The triples involving 1,551,593 or 1,551,623 already have their other entry protected by a pair, and the triple involving 1,551,383 and 1,551,499 already has 1,551,619 protected. These two menus are disjoint and each needs another site. Finally two triples have the already protected 1,551,919 or 1,551,943 and need one of {1,551,793; 1,551,883}. The other two triples meet exactly at {1,551,793; 1,551,911} and need two protections apiece. Thus with only two choices in that region both shared sites are forced, and they also satisfy the first two triples. The groups of extra constraints use disjoint positions, so their bounds add.

The [uniform-versus-planted concept](https://github.com/eliottcassidy2000/abstract-structures/blob/c844a1b6fad8d0ca2f7b6bb539e7a5078c928a16/abstract-concepts/gilbreath-residue-panels-planted-versus-uniform.md) is relevant: both the ordinary and the doubly protected results here exclude every wrong-apex compatible tape under the stated losses, not merely perturbations of the actual tape. They do not address the leading prime-2 wall.
