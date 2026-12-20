# Fixed tetrahedron detects any cyclic torsion; bounded-weight prisms detect Fermat and Mersenne factors

This extends [Hardy's integral colored-cubic classification](https://github.com/eliottcassidy2000/math/blob/3577ae1a1364037240a197178e0843b84de74acc/research/hardy-gilbreath-cubic-palette-bipartite-smith-law.md) and [Neményi's arbitrary-order triangulated Moore bank](https://github.com/eliottcassidy2000/math/blob/48503e02eb41ee7ec6e75f6a3efbea6e9d2df6f1/research/nemenyi-gilbreath-triangle-mask-moore-torsion.md). The carrier below is a weighted additive edge-report model, not the unweighted tournament orientation model or a consecutive-prime theorem.

## Universal single twist on K4

Take the three opposite-edge matchings of K4 as colors X,Y,Z. Use two source coordinates (u_v,v_v) at each vertex and one report per edge. Reports sum the following two local endpoint forms:
```
X: u_v; Y: v_v; Z: a_v u_v+v_v.
```
Set a_v=1 except at one marked vertex w, where a_w=m+1, m≥1.

**Claim.** The six-by-eight integral observation matrix has Smith factors (1,1,1,1,1,m), every proper row subset is onto over every abelian palette, and the entire uniform read has index |A/mA| in A^6. This uses a single weight change on a fixed tetrahedron.

Present its cokernel by the edge generators and the two source-coordinate relations at each vertex:
```
[X(v)] + a_v[Z(v)] = 0,
[Y(v)] + [Z(v)] = 0.
```
Write t_v=[Z(v)]. The Z edges identify their endpoint t's directly, the Y edges do likewise up to their common negative generator, and the unmodified X edge does the same. Deleting the marked X edge leaves K4 connected, so all t_v=t. The marked edge imposes (m+1)t=t and no further condition. Every edge generator is ±t because each X edge has an unmodified endpoint. Thus the cokernel is Z/m; projecting away any one report kills its generator, so every proper row bank is integrally onto. The same result over an arbitrary finite abelian A follows by tensoring the cokernel presentation with A. There is exactly one signed checksum modulo mA. For m=0 the identical construction gives a free cyclic cokernel; m=1 gives no defect.

The original difference-only read is also possible with the smallest bipartite cubic simple host K3,3, using its proper three-edge-coloring. In its signed incidence presentation the backbone identifies t_v with alternating signs across edges; the marked X edge again imposes mt=0. The graph minus that edge is connected and all remaining report generators are ±t. Thus a single nonunit coefficient gives the same torsion at nine reports while retaining endpoint differences, rather than changing to sums.

## Bounded coefficients: a cubic prism with torsion 2^r−s

Use the prism C_r square K2, with two r-cycles and a matching joining corresponding positions, r≥3. There is a pair (u_{i,b},v_{i,b}) at each vertex, b=0,1. Let the three local ports be outgoing rim, incoming rim and vertical matching. At each position the vertical report is the sum of 2u+v at its two ends. The rim report from (i,b) to (i+1,b) is the sum of u_{i,b} and v_{i+1,b}, except at the last edge where the u term carries a sign s∈{+1,−1}, the same on the two rims. All coefficient magnitudes are at most two.

Let t_i be the generator of vertical edge i. The two local relations say that the outgoing generator is −2t_i (−2s t_i on the final step) and the incoming generator is −t_i. Accordingly both rims impose exactly the same chain
```
t_(i+1)=2 t_i, i<r−1,
t_0=2s t_(r−1).
```
All generators are ± powers of two times t_0; the sole remaining relation is (2^r−s)t_0=0. Its modulus is odd, hence every edge generator is a generator of the full cyclic cokernel. Every proper row deletion is integrally onto, and the Smith form has 3r−1 unit factors and one factor 2^r−s. When r is even the rims can also be globally colored X,Y alternately, with Z vertical; the local naming of outgoing/incoming ports can be interchanged at alternate vertices. For odd r we use the marked ports only, not a claimed alternating two-edge-coloring.

**Consequence.** At r=2^j (j≥2), negative final sign realizes the Fermat number 2^(2^j)+1 as the only hidden torsion index, while positive sign realizes the Mersenne number 2^r−1. Over F_p there is dependence iff p divides that number, and every proper family is independent. This encodes their factors uniformly without assuming primality; Zsigmondy's primitive divisors specify genuinely new failing characteristics on the positive-sign rungs, but the model supplies no exclusion of later Fermat primes.

## Replay and scope

Row reduction checked every m=1,…,40 on K4, every r=3,…,10 and both signs on prisms, in characteristics 2,3,5,7,11,13. Full ranks match the displayed single nonunit factors; deleting every individual row gives full row rank. Total 3648 exact modular rank cases, no mismatch.

This compares Hardy's unit-coefficient dichotomy (free or order two) with a fixed graph carrying arbitrary cyclic torsion when local forms are weighted. The stronger bounded-weight prism keeps the complexity in the length of a geometric seam. It does not assert restrictions on arithmetic primes or construct an arithmetic Frobenius descent object.
