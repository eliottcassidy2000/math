# Exact all-solution degree from one near-identity return

The [universal embedding degree](https://github.com/eliottcassidy2000/math/blob/f121fed99a884756a8025f227519a93143f6d4dd/research/absolute-shtuka-relative-affine-clock-sharp-universal-degree.md) is a worst-case common multiple. For a particular constant or finite-residue Frobenius equation, the exact relative degree containing **all** solutions has an eventual law determined by a single matrix divisibility depth. It is not the same as the [minimum degree admitting one solution](https://github.com/eliottcassidy2000/math/blob/cf80f470d7375a3732101763c5d692d5a281e1dc/research/absolute-shtuka-affine-minimum-degree-eventual-smith-law.md).

Represent the persistent affine return by a homogeneous matrix M over Z_p. Set a=1 for odd p and a=2 at p=2. Let N be the exact order of M modulo p^a, and put v=min valuation of the entries of M^N−I, taking infinity when this matrix vanishes. Then for every k≥a the exact degree containing all precision-k solutions is
```
N · p^max(0,k−v).
```
For k<a one directly reduces the return. A finite-order return is precisely v=∞ and the degree then stabilizes at N. The valuation v is invariant under any integral affine change of coordinates: conjugation by integral invertible matrices preserves membership of a matrix in p^j M_(d+1)(Z_p) in both directions.

**Proof.** A degree contains all solutions iff its return power fixes the whole affine register. Testing at the origin and at the d basis points is equivalent to checking the homogeneous matrix is identity, so the sought degree is its order. At k≥a this order is a multiple of N. The kernel of reduction to p^a is a p-group, so only successive p-powers of M^N need testing. The binomial valuation identity of the minimum-degree proof gives v_p((M^N)^(p^j)−I)=v+j whenever v is finite: apply it column by column and take the smallest valuation. This gives the displayed order exactly.

**Finite detection.** To measure the first growth digit, obtain M at the small base precision a by the universal reconstruction and read N. Keep the same marked affine frame while lifting precision, testing the power N. The first nonzero digit determines v, and afterward no higher-precision order search is needed. If the power keeps vanishing, a finite check gives only a lower bound on v, not proof of finite order. For example, at odd p the affine maps x↦x and x↦x+p^H agree through H digits but have maximal degrees 1 and p^(k−H) at k>H. More strikingly the maps x↦x and x↦(1+p^H)x have the **same minimum** degree one at all precisions, even though the latter's full degree grows as p^(k−H). The coefficient-ring Frobenius model realizes either affine return.

This is a local descent check. It does not bound the representation height of the frame or give arithmetic gluing across primes.
