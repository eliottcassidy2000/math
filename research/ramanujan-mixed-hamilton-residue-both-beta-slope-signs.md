# Both beta-slope signs at every mixed dyadic–ternary Hamilton residue

**PROVED:** for any a,b≥1 and odd residue u mod 2^a3^b there are arbitrarily large strong tournaments realizing u with either prescribed strict sign of b_1, the coefficient of y in the shifted odd-cycle pack polynomial P(y−1), and with b_0<0. This adds a sign constraint to the [mixed residue stock](https://github.com/eliottcassidy2000/math/commit/140b1adca4947be43ef9c9548f453da527bebe92). The more general all-modulus congruence target alone is already achieved by [an older fixed-order controller](https://github.com/eliottcassidy2000/each-problem/commit/4d1bf21eeb2e97bfbd47b333c5ccc89bd501d9b8); the result here preserves an additional beta sign. It also extends the [opposite-sign endpoint-wrap examples](https://github.com/eliottcassidy2000/each-problem/commit/a92d35dd1744b51ae77bc2e50b2201b19092f666). No exact prescribed integer count is claimed.

## Positive sign: one-apex deletion and isolated doubled contacts

Take a transitive deletion on N vertices numbered 0,...,N−1 in directed increasing order. Add one apex with outgoing contacts to a set O and incoming contacts from its complement. Every directed cycle must contain the apex, so no two can be packed. For i in O and j>i outside O, a directed odd cycle from apex to i to j to apex chooses an even-size subset of the intermediate vertices. Thus the number of odd cycles C is exactly

    C = Σ_(i∈O) 2^(N−i−2) − Σ_(i<j in O) w(j−i),
    w(1)=1, w(d)=2^(d−2) for d≥2,

provided the last deletion vertex is not in O. The first sum counts hypothetical all-later incoming contacts (the intervening subset may contain other outgoing contacts, correctly counted since it need not touch the apex), and the subtraction removes invalid last contacts. The first term follows by summing w over a nonempty suffix.

Choose g disjoint adjacent pairs of outgoing contacts; separate each pair from the next by at least a+2 in index distance between any distinct groups. All outgoing positions are at least a+2 from the right endpoint. Optionally add one isolated outgoing contact similarly separated, with either chosen parity of its position. Then modulo 2^(a−1) the first sum and all inter-group terms vanish, leaving C≡−g. For a=1 this is vacuous, and choose g=0. Hence H_X=1+2C≡u mod2^a by taking g=(1−u)/2 mod2^(a−1), with 0≤g<2^(a−1). The notation for the division means choose any odd integer representative before reducing.

Modulo3 each adjacent pair cancels in the first sum (opposite parities); every cross-group pair contribution factors as (−1)^i(−1)^j, so all contributions between one doubled group and another group sum to zero. The within-pair subtraction is exactly −1. Therefore C≡−g mod3 without an isolated contact. Adding an isolated contact changes C by either +1 or −1 mod3 according to its parity relative to N. The same large-spacing guards still preserve the dyadic residue. We can prescribe C arbitrarily mod3 with this single optional contact.

As before let Z_X=Σ_S H(X[S])H(X−S). The exact marked support identity when no pair of cycles is disjoint is

    P_X(x)=1+C x,
    R_X(x,1)=2^n+W(x+2),  W=Σ_(odd cycles)2^(n−length),
    Z_X=2^n+4W,

where n=N+1. Each cycle length is 3+even, so modulo3 every cycle contributes the same residue 2^(n−3) to W. Hence

    Z_X ≡ 2^(n−3)(2+C) mod3,    H_X≡1−C mod3.

Both are units exactly when C≠1 mod3. Select C in {0,2} so that H_X≠u mod3. This is always possible. We have constructed one block X with prescribed dyadic H residue, useful ternary unit H/Z, and at most one odd-cycle pack.

Pad X by t≥a singleton blocks, then apply the strong endpoint wrap. As usual H'=H_X+2^t Z_X, so choose t (modulo 2·3^(b−1)) by the primitive root 2 mod3^b to obtain the desired ternary target. The wrap is strong and the count remains in the prescribed dyadic class. Increase t by any multiple of the period for arbitrarily large orders.

The full shifted beta coefficient comes from the literal polynomial

    P_wrap(x)=1+C x+2^(t−1) x[2^n+W(x+2)].

At x=y−1 the coefficient b_1=C+2^(t−1)2^n is strictly positive, and b_0=1−C−2^(t−1)(2^n+W)<0, without needing asymptotics. Thus every mixed class has a positive-slope strong witness, even though the base itself may not be strong.

## Negative sign: congruence-neutral stock padding

Use the earlier stock construction with B5,B11,B13 having (H,Z)=(5,32),(11,100),(13,104) and the same target u. Increase the number of B5 copies by a sufficiently large common multiple of the orders of 5 modulo 2^a and 3^b and of 32 modulo 3^b. This leaves both needed H residues unchanged and the Z residue mod3^b unchanged. In particular the same t congruence remains valid. Choose at least six copies of B5.

All these stock blocks have at most one cycle in any pack (order ≤5), so R_i(y−1,1)=2^n_i+W_i(1+y), W_i≥0. For B5, Z=32 and n_i=4 gives W_i=4, hence R_i'(0)/R_i(0)=1/5. Put A(y)=∏P_i(y−1), B(y)=∏R_i(y−1,1). The shifted polynomial of the wrapped board after t singleton blocks is

    A(y)+2^(t−1)(y−1)B(y).

Thus b_1=A'(0)+2^(t−1)B(0)[1−Σ_i R_i'(0)/R_i(0)]. The sum is at least6/5, all terms nonnegative. As t grows along the prescribed congruence, b_1 becomes strictly negative; b_0=A(0)−2^(t−1) B(0) also becomes negative. This produces arbitrarily large boards with the same mixed residue and the opposite prescribed sign.

## Transfer and limitations

The old endpoint-wrap identity is exact at polynomial level ([source](https://github.com/eliottcassidy2000/math/commit/2f053cd3c669e4d9bc659cddab95899314d132d3)). The positive construction exploits the single apex rather than the three-module constant-response exterior: a pair of nearby contacts contributes exactly one low binary unit, while a distant isolated contact moves only the ternary register. The cost of isolating groups is O(a·2^a) vertices, and the last ternary correction remains O(3^b). The negative construction uses repeated congruence-neutral stock and the sum of marked logarithmic slopes, not an appeal to typical random signs.

Compare [two simultaneous low-modulus lifts](https://github.com/eliottcassidy2000/each-problem/commit/fab1347f8baf72c33f3a29afd21faafb2d0c6ca5) and the [seven-site constant-response obstruction](https://github.com/eliottcassidy2000/each-problem/commit/8ed0c18ceea86ff2f929978d62d98f6df0cef784). The present positive/negative sign control does not retain a constant physical +2 response; that remains a different important target. No exact H coverage, fixed-order sign saturation, or Chan–Pak resolution is implied.

**Exact finite replay:** for a=1,…,7, every 0≤g<2^(a−1) and each of no isolated contact / even isolated / odd isolated contact (381 cases), place adjacent pairs at j(a+4),j(a+4)+1, place optional isolated contact at or after g(a+4)+2 with the chosen parity, and leave at least a+4 terminal positions. Sum literal O-to-I pairs with w(d) and weighted even-subset binomial sum W per pair = 2^(N−2−d)(3^d+1)/2, where d is the number of intervening deletion vertices. All dyadic residues, exact C mod3 formulas, and Z mod3 unit tests agree. The full unbounded construction follows from the proof, not this finite family.
