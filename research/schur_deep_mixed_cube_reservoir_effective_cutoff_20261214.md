# A full-support cube reservoir gives an effective sharpness cutoff

The [pruned finite box](https://github.com/eliottcassidy2000/math/commit/1c22401c61ed81bd52e4930dbc9d29bf206cf98d) removes independently tileable strata from the depth test. Here they do more: a single top mixed stratum can absorb the unresolved pure prefixes at an **explicit** depth, without testing that finite box. This is complementary to the [non-effective mixed periodicity theorem](https://github.com/eliottcassidy2000/math/commit/9f69c9712d7ae786d788f07ac08d463ce26ccb28).

**Theorem.** Let S be a set of at least two odd primes congruent to 1 mod 3, each of odd doubling order h_p and with 3 not dividing (p−1)/h_p. Write

    s_p = v_p(2^h_p−1),
    T_p = s_p + max_{q∈S, q≠p} v_p(h_q).

At any exponents a_p≥T_p+s_p+1, the odd additive-order doubling orbits of g=∏p^a_p admit floor(O(g)/3) disjoint Schur triples. Thus the exact three- and four-hop reflection count is (m+1)/2−ceil(O(g)/6) in the [short-hop model](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f). Extra primes of even doubling order can be included freely, and primes whose odd doubling quotient has index divisible by three add only tileable strata by the [single-stratum criterion](https://github.com/eliottcassidy2000/math/commit/7495657d60df768162344eba9afed57157344ebf). The threshold is computed using only S; the reservoir lives inside that submodulus.

## 1. Leave only a small pure prefix

Let B_p=((p−1)/(2h_p))p^(s_p−1), so every stable pure layer carries 2B_p orbits. Use the [adjacent strip theorem](https://github.com/eliottcassidy2000/math/commit/1dda3009d371f61e1f85113497a4617638c09926) to tile triples of pure layers from the top down, leaving u_p=s_p−1+((a_p−s_p+1) mod 3). Thus u_p≤s_p+1. Leave every orbit in these prefixes initially unmatched. The unstable part u<s_p has total L_p with

    L_p/B_p = 2(1−p^(1−s_p))/(p−1) < 1/3

since p≥7. So the donor count R_p≤4B_p+L_p; when B_p is 1 or 2, s_p=1 and R_p≤4B_p. All other mixed strata can tile by six-class packets.

## 2. One top antipodal pair accepts any of these donors

In the top stratum U_g/⟨2⟩, let A be a representative of an arbitrary unit orbit, and let W be a representative of a pure-prefix orbit. The only nonzero local coordinate of W is at its prime p, and there W is divisible by p^(a_p−u_p), hence by p^T_p.

The global subgroup ⟨2⟩ contains every principal p-unit congruent to one modulo p^T_p, supported solely at p. To check this, raise 2 to the lcm of the doubling orders at all other coordinates. The p-part of that lcm is p^(T_p−s_p), whereas the local doubling order has p-part p^(a_p−s_p). The remaining cyclic p-primary subgroup has order p^(a_p−T_p), exactly that of the required local principal subgroup. Hence 1−W/A is in the global doubling subgroup. The relation A+(W−A)=W consumes precisely the orbit of W and the two chosen opposite top orbits.

The top stratum is partitioned into six-class packets by a primitive cube root outside ⟨2⟩. CRT gives at least four choices because |S|≥2, and at most two elements of order three can lie in the cyclic subgroup. Each packet normally holds two unit triples. For every group of three donors, open one packet and use its three opposite pairs instead. This covers all six removed unit labels and the three donors, converting two triples to three. We leave only R mod 3 donors, where R=ΣR_p; every other stratum was tiled.

## 3. Capacity is automatic

For k=|S|, the top quotient has at least 2^k·3^(k−1)∏B_p orbits. Indeed the product of the local indices is ∏2B_p, and every local doubling order contains a factor of three; the quotient of the product of orders by their lcm contributes at least 3^(k−1). The number of available opposite pairs is therefore at least 6^(k−1)∏B_p.

We need 3 floor(R/3) pairs. For k≥3, use R<(13/3)ΣB_p≤(13/3)k∏B_p≤6^(k−1)∏B_p. For k=2 with both B's at least two, use B_1+B_2≤B_1B_2. If one B equals one and the other is at least three, 4+(13/3)B≤6B. For (1,2), both primes have s=1 and R≤12, exactly the capacity bound. For (1,1), R≤8 and we need at most six pairs. This proves the theorem.

## Example and check

At 7^5·73^4·337^4, the shared cutoffs are (2,1,1), and the remaining pure depths are (2,1,1). There are 28 donors. The top quotient has 16128 orbits and the whole modulus has O=1087402. Opening just nine top packets absorbs 27 donors and leaves one, giving exact deficit 181234.

An exact CRT replay took g=6156037320419806545607 and base projection modulus 49·73·337=1205449. It found a primitive root ζ=2948584134401902743800, and selected the first nine disjoint packets by increasing baseline orbit representative. For each packet use A,Aζ,Aζ² as antipodal anchors. The 27 checks verify that W−A has the same projected doubling orbit as −A; projected quotient size is preserved, so this certifies actual antipodal labels at the full product. The packet replacement is constructive at arbitrary admissible depths, not a test that happens to halt at this example.

This result concerns finite short routes. It assumes every bad prime in the support is 1 mod 3, so that all mixed strata tile; it does not make the general fixed-support defect staircase effective when some mixed strata remain nonpackable.
