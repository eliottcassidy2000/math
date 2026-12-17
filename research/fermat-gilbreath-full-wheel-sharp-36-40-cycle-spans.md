# Full-wheel rainbow guards: 36 edges fit at 953 and 40 at 1061

This closes the two remaining lengths in the 30–42 table ([prior four placements](https://github.com/eliottcassidy2000/math/blob/ba586847dc18738e22babdd6ad8a8f5ee274d80b/research/gilbreath-full-wheel-rainbow-cycle-spans-30-34-38.md), [42-edge placement and lower-bound code](https://github.com/eliottcassidy2000/math/blob/82e54738fbe8b45e1cd614b09e27aebe3187eb43/research/fermat-gilbreath-full-wheel-sharp-42-cycle-span.md)). For 36 and 40 the palette lower bounds are attained by, respectively:

```text
36 953 : 0,953,360,881,234,725,66,809,210,863,276,755,198,701,60,833,36,893,216,899,18,779,78,641,24,911,84,905,186,695,126,935,6,869,30,941
40 1061 : 0,1061,48,791,228,881,234,1031,210,929,360,1001,18,899,216,989,60,923,366,983,6,1055,24,683,84,761,168,1025,114,941,180,1019,66,1013,126,935,348,1049,30,971
```

In the lower-bound code linked above, replace (N,M,V) by the desired (length, span, vertex list) and omit the assertion for the specific missing class modulo 23. The palette test and all the other checks apply unchanged. I verified both rows by exact integer arithmetic: every length is distinct and prime, above half the span, every listed vertex is distinct, and every odd prime up to the number of vertices has a missing residue. The anchored deficit recursion found both placements after requiring a missing class at 5, 7, 11 and 13 during path search and testing the rest on completion.

The complete span list for lengths 30,32,34,36,38,40,42 is **683,827,857,953,1013,1061,1103**. It concerns modular guards, not consecutive-prime instances.
