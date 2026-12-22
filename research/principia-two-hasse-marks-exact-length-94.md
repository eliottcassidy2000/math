# Exact shortest two-mark resonance: 94 digits at moment 2489

This matches [Kaczynski's integral-envelope exclusion through length 93](https://github.com/eliottcassidy2000/math/blob/a42f89aba7b359ea6755c05396b1e079b63bfba4/research/principia-two-hasse-marks-integral-length-lower-94.md). At the critical moment q=2489 from the [all-order Hasse threshold](https://github.com/eliottcassidy2000/math/blob/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307/research/principia-all-hasse-marks-exact-resonance.md), the **minimum common word length is 94**. The witness below is an exact finite certificate, not a claim that arbitrary two-moment images are gap-free.

Write the carries as y[0]=289 and y[94]=0 and the digit differences in the same order as e[j]=81*y[j]−64*y[j+1]. The carry sum including the endpoints is −1088; its indexed sum is 5184. Indeed these two conditions are equivalent to Σ e[j]=Σ j e[j]=0 with the given endpoints. The weighted sum with weights 81^(93−j)64^j telescopes to 289*81^94. Thus it is zero modulo 81^94 but not zero over the integers. Every difference is in [−4978,4978], realizable independently by two q-tuples of digits in {−1,0,1}.

```python
y=[289,288,287,286,285,283,281,278,275,271,266,259,251,240,227,210,188,161,127,84,29,-40,-128,-239,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-289,-288,-289,-289,-289,-289,-288,-287,-286,-285,-283,-281,-278,-275,-271,-266,-259,-251,-240,-227,-210,-188,-161,-127,-83,-28,42,130,241,289,289,289,288,287,286,285,284,282,280,277,273,268,262,254,244,232,217,197,172,141,102,52,0]
q=2489
L=94
assert len(y)==L+1 and y[0]==289 and y[-1]==0
assert sum(y)==-1088 and sum(i*v for i,v in enumerate(y))==5184
e=[81*a-64*b for a,b in zip(y,y[1:])]
assert sum(e)==sum(i*v for i,v in enumerate(e))==0
assert max(map(abs,e))==2*q
assert sum(v*81**(L-1-i)*64**i for i,v in enumerate(e))==289*81**L
```

To find the witness, first optimize linear combinations of the two carry marks by dynamic programming on the integer carries. Take the pointwise minimum of two supporting paths, then raise legal coordinates one at a time until their total is correct. Finally exchange a unit between an early and a late legal coordinate; this preserves the total and changes the indexed sum by exactly the distance between the two sites. Greedily using such exchanges reached the target in this instance. The explicit checks, not the greedy search, prove existence.

Three archive draws: the [colored Ferrers stripes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ferrers_zeckendorf_stripe_lanes_20261203/README.md) show why actual zero slots matter for adjacency; the exchange test only checks the neighboring transitions, but must retain the indices. The [220/820 double-null row](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/aliquot_220_820_double_null_log_zeta_20261209.md) suggests preserving one null exactly while adjusting the other, not using a common weighted proxy. The [harmonic sphere corner](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/harmonic_sphere_corner_tetrahedron_20261207/README.md) suggests the final independent check: the two marks vanish while the terminal boundary remains nonzero. These are construction choices in the unrestricted signed carry model, not a pinned-phase or Collatz proof.
