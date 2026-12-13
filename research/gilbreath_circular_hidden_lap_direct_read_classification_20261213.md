# Circular readouts with a hidden lap: exact classification for direct bits

This closes the direct-marked-bit case left open by the [visible winding criterion](https://github.com/eliottcassidy2000/math/commit/94ffa6f9c28b817f047c23af23977a08cb3158b2). A family of cyclic interval-count measurements over Z/P has cut vertices 0,...,s−1, and each directed edge i→j has wrap mark w=1 if it crosses cut 0, 0 otherwise. The observation is U_j−U_i+wT, where T is the total Hamming weight. We do not discard choices based on prime admissibility.

## Connected endpoint graph

Choose a spanning tree and integrate the unit-lap homogeneous system V_j−V_i=−w along its edges, with V_0=0, using integers. Put V_s=1 and d_i=V_i−V_(i−1) for i=1,...,s. Let h be the gcd of signed wrap sums on cycles, taking zero for a tree. For two tapes with the same arithmetic observations, their difference modulo P is t*d where t is their total difference modulo P, with h*t=0 modulo P. Conversely these generate all modular kernel vectors. The sum of entries of d is exactly one.

A nonzero modular kernel vector is a *physical* collision of binary tapes precisely when its entries are all in {0,1,−1}. Such a vector has a unit entry (otherwise every entry is zero and the sum t is zero). Hence t itself is a unit. The connected graph therefore has a collision iff both conditions hold:

1. h vanishes modulo P.
2. All nonzero d_i modulo P belong to one pair {a,−a} for a unit a modulo P.

For sufficiency multiply by a^{-1}; realize each resulting +1 or −1 with a 1 in the appropriate one of the two tapes. Necessity is the unit observation above. In this case *any* coordinate with d_i not zero modulo P separates all collisions with one binary read. Otherwise no added read is necessary. The test applies over nonprime P as well.

For instance take four cuts and clockwise windows 1→0, 0→2, 3→1. They form a tree with V=(0,1,0,2) and d=(1,−1,2,−1). At modulus 5 they recover every binary tape without a lap reading or any extra bit (1 and 2 are not a signed pair); modulo 3 there is a collision and exactly one extra bit is needed. Thus invisible winding does not imply an extra read by itself.

## Disconnected graph: optimize over connecting marked bits

For c components choose c−1 adjacent cut pairs that connect the contracted graph in a spanning tree. Reading each corresponding branch bit is equivalent to adding one length-one arithmetic window. The connected test now decides whether these reads suffice. If they fail, one more direct read always suffices. Conversely any c−1 direct reads that do not connect the components leave a nonzero even alternating perturbation in the kernel, as in the previous lower bound. Thus the minimum number of **direct marked branch bits** is c−1 exactly if some connecting spanning tree passes the connected test, and c otherwise. This is an exact finite procedure, though the spanning-tree search is not promised polynomial; for c=1 the test is immediate. It does not classify arbitrary linear read banks with c−1 rows in the hidden-lap case.
