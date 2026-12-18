# The named 31-label remainder has a three-phase exact-one obstruction

The [seven-orbit binary repair](https://github.com/eliottcassidy2000/math/blob/7c01f6512cf56b9d22f1f9b6e90e4f98d6da8bc4/research/tournament-31-steiner-residual-seven-orbit-parity.md) and the [full maximal-bank parity census](https://github.com/eliottcassidy2000/math/blob/46242f5930681da8a18e1837839dfb67639e013d/research/tournament-31-all-maximal-cyclic-packing-parity-remainders.md) admit a small independent certificate of exact-one failure for the **named** bank.

The doubling map on the 15 undirected distances gives three 5-cycles:

    X={1,2,4,8,15}, Y={3,6,12,7,14}, Z={5,10,11,9,13}.

The 15 remaining distinct-distance signatures have five each of types XXY, YYZ, ZZX, as the list below verifies. Consequently an exact cover of all distances using some of these signatures would have to choose u,v,w with

    2u+w=5, u+2v=5, v+2w=5.

The equations force u=v=w=5/3, so there is not even an integral signed combination of these legal orbits realizing all distances once. Equivalently give the three cycles weights 0,1,2 modulo 3. Every legal starter reads 1; each progression starter reads 0 (its repeated distance and doubled one lie in a single cycle); the all-one distance target reads 0. A cyclic parity repair containing j legal orbits also has to reproduce this character **if** its integer multiplicity vector is required to be all ones, which the binary equation alone does not enforce. No exact-one solution can use any progression, since one physical pair distance would then be used twice.

For the terminal bank its 15 distinct-distance signatures are:

    XXY: 1/7/8, 1/3/4, 2/14/15, 2/6/8, 4/12/15
    YYZ: 3/9/12, 3/7/10, 5/12/14, 6/11/14, 6/7/13
    ZZX: 1/9/10, 2/11/13, 4/5/9, 5/11/15, 8/10/13

This is the three-times-five clock behind the specific complement. It does not say every maximal packing has this profile, nor does aggregating by distance exclude a noncyclic sheet: a noncyclic sheet uses individual translations, not a whole signature at once. In the seven-orbit witness the repeated distances 2,9,11 have weights 0,2,2, so its actual weighted excess over all-ones has nonzero residue 2 mod 3 even though all three excesses vanish mod 2.
