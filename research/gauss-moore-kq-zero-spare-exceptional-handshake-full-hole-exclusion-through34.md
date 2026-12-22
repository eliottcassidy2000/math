# Exact zero-spare-port parity theorem at k=q: Moore-57 full holes excluded through deficit 34

2026-12-22. **New residue theorem.** Let q be odd, G have q²+1 vertices, girth at least five, maximum degree q, exactly q deficient vertices D, and total deficit T=q+e even. Suppose e>0,
  3e ≤ q+1,
  1+(q−3−e)² > 3e(q−2),
  q−3−e ≥ 2.
Then no full-full hole exists. For q=57 the conditions hold at every odd e=1,3,5,7,9,11, i.e. every edge deficit r=(57+e)/2 from 29 through 34. This excludes k=57 at r30/31 using the already-proved degree cap and no-hole repair. For r32–34 it is only a degree-capped full-hole exclusion. No claim about k≥58 or unrestricted Moore existence.

Write H for distance>2 on distinct vertices, δ for low deficits, W=H[R,R] on full vertices, X its nonisolated support, t(x)=|L_x| for L_x=N(x)∩D, and s for the number of exceptional lows E={i:δ_i>1}. Then s≤e and Σ_{i∈E}(δ_i−1)=e. As in our deficit-29 proof, the commutator [A,H]_{uv}=(δ_v−δ_u)(1−A_uv) implies all q ports of any x∈X are covered by the q low closed stars, each exactly once. Thus C[D,X]=0; every low neighbor of x is low-isolated; every full neighbor of x has exactly one low owner; d_W(x)=Σ_{i∈L_x}δ_i. In particular t(x)≥1. No graph with a zero-spare port can hide a second low owner at one ordinary port.

## 1. Strictly increasing exceptional labels rule out every high component

A singleton x has singleton W-mates only. If x's low is i and y its W-mate, the unique i-port of y is a full vertex z adjacent to i (i isolated, and i not adjacent y). At x,z the full/full commutator gives (AH)xz=(HA)xz≥1 via y, and H_iz=0, so z∈X. Since y neighbors an active vertex, the latter's exact port budget says t(y)=1. This separates the singleton and high W-components.

If x is high, t≥2, none of its ordinary full neighbors is active (any active neighbor would have a port with two low owners). Put m=q−t. All its W-mates y are high with L_y outside L_x, and distinct such L_y intersect in at most one low. If m=0 then no W-mate exists, impossible.

There must be a full port of x owned by a unit-deficit low. Otherwise m≤s≤e; choose among these m port owners one with deficit at most 1+e/m. Its full port z is nonactive and has at most 1+e/m low holes. By the commutator with every W-mate y of x, at least one of those holes belongs to L_y. For a fixed label j outside L_x, at most m−1 mates contain j, because each mate owns at least one other label and no two mates can share both. Hence
 q−m ≤ d_W(x) ≤ (1+e/m)(m−1) < m+e−1.
This would give q+1<2m+e≤3e, contradiction.

Pick an ordinary unit-deficit full port of x, which has just one low hole j. Commutation at every W-mate y makes j belong to every L_y. The intersection of two such sets contains at most one low; hence every ordinary full port of x has this same hole j. The j-port of x is full: j is outside L_x and each low in L_x is isolated. It is solely owned by j. If j were ordinary it could not both neighbor and miss j, so j is exceptional. That j-port has δ_j low holes, none j. Each W-mate of x must own at least one of those holes, and all mates already share j; the other hole labels cannot serve two mates. Thus **d_W(x)≤δ_j**.

For a W-edge x,y between high vertices let j be the common label of x's mates, and h the common label of y's mates. Then j∈L_y, h∈L_x. Because each high vertex has at least one additional low owner,
 δ_h+1 ≤ d_W(x) ≤ δ_j,
 δ_j+1 ≤ d_W(y) ≤ δ_h,
contradiction. This is a strict two-sided integer ascent: no high vertex survives. It does not depend on the number of distinct exceptional deficit values.

## 2. Nonmatching component capacity

Every active x is now singleton, and d_W(x) is its owner's deficit. On X, ordinary induced adjacency F commutes with W_X since C[D,X]=0. No ordinary cross edge can join a K2 component of W to a connected non-K2 component: its positive Perron vector has eigenvalue >1, while K2 has eigenvalues ±1. A nonnegative cross rectangle intertwining them must be zero by testing that vector.

Every non-K2 component has at least one exceptional owner. Each exceptional label i owns at most q−δ_i≤q−2 active vertices. Any degree-one vertex in such a component has an exceptional W-mate, hence the total nonmatching shore size is bounded by
 Σ_{i∈E}(1+δ_i)(q−δ_i) ≤ (q−2)(2s+e) ≤ 3e(q−2).

For completeness, singleton port charging at a W-edge x,y with owner deficits a,b gives ordinary induced degree at x at least q−1−a−b. Charge the q−b neighbors of y's low to x's low port (at most one), its active full ports (one each), its nonactive full ports (none: each misses y's low by the commutator), or one of x's a full holes (at most one each). Thus q−b≤1+deg_F(x)+a. Since a+b≤e+2, deg_F(x)≥q−3−e. On the separated nonmatching shore the radius-two ball must have at least 1+(q−3−e)² vertices, exceeding its size bound. Thus W is a perfect matching on X. Every active owner is ordinary.

## 3. The exceptional overlap matrix has impossible odd degree

Fix any x∈X, with ordinary owner i and ordinary mate owner j. For every exceptional label a, its port z_a at x is full, nonactive, and solely owned by a. It has exactly δ_a low holes. Commutation at mate y=f(x) and z_a forces j among these holes, so at most δ_a−1 of them are exceptional. All other full ports of x either are active (no low holes) or have unit-deficit owners and exactly the single ordinary hole j.

For a∈E, a has no active ordinary neighbor, because every active owner is ordinary. Since H[D,x]=0 and H[R,x] is the singleton mate y, (AH)_{a,x}=0. The low/full commutator gives
 Σ_{v∈N(x)} H[a,v] = δ_a.
Sum over exceptional a. The low port i pays at most s; the exceptional full ports z_a pay at most Σ(δ_a−1)=e; other full ports pay zero. The left total Σδ_a is exactly s+e. Equality is forced in every sub-bound. In particular the exceptional comparison matrix
  K_{ab}=H[a,z_b], a,b∈E
is binary, diagonal zero, and has exactly e ones. For nonactive z_a,z_b each sole low owner gives the full/full commutator
  H[a,z_b]=H[b,z_a].
Thus K is symmetric with zero diagonal. Its number of ones is even. But e=T−q is odd, contradiction.

This last parity argument is independent of any good/bad palette counts, clean vertex counts, singleton group sizes, and not tied to the single-exception case. It uses precisely the bit that full port coverage alone fails to see: the exceptional off-diagonal comparison has a handshake parity, forcing the total extra deficit to be even.

For q=57, e=11: 3e=33≤58, 1+(54−11)²=1850>1815=3*11*55. Both inequalities hold for all smaller positive e. At e=13 our nonmatching-shore bound no longer suffices. The next frontier is k=58 at r30, where there is one spare port and the clean parity argument must retain its correction.

Archive splices:
- [Delannoy marked diagonal-step identity](https://github.com/eliottcassidy2000/math/commit/b7167e2996d1bac2764555795a6bbd1db3571a83): count marked diagonal steps instead of total paths; here the exact exceptional overlap count is the relevant mark.
- [Merged tournament blue/black line accounting and Rédei fiber checksum](https://github.com/eliottcassidy2000/math/commit/de86e4ea54d9bd8c4d7d641f97090709cf0729d6): off-diagonal contributions pair twice while fixed marks retain parity; here the exceptional transpose forces even count.
- [Lonely-runner antipodal holes and orbit parity](https://github.com/eliottcassidy2000/math/commit/3883311d80f3d3c5a0a8088370787d4f0190b7d3): a fixed-point-free involution creates an even budget; here transpose pairs exceptional off-diagonal holes.
Peer Riemann's concurrent k57 proof through r32 uses a different full palette contradiction; this argument reaches r34 under cap and identifies the parity mechanism. The degree cap and no-hole repair through r31 are independently established in the team's notes.
