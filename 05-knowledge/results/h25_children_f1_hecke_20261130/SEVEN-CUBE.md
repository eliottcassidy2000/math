# A marked sevenfold extension on all eight states

**FINITE-EXACT.** Let $T_d$ be the labelled seven-vertex tournament with mask 278 XOR the bundles 1310740, 4099, 33536 selected by the low, middle, high bits of $d$. Unordered pairs are in lexicographic order starting at bit zero. A set bit means the smaller vertex wins. Then $H(T_d)=25+2d$ for $0\le d\le7$. Write $R$ for a mask of old arcs to reverse. For a new apex 7 write $m$ for the seven-bit mask whose bit $i$ is set precisely when $i\to7$. The operation first reverses $R$, then adjoins the apex.

There are three different conditions one can put on the resulting eight-vertex tournament $W$.

* **One physical repair arc suffices for every scalar multiple.** With a state-dependent apex, flipping $(3,6)$ (mask 131072) works at all states except 27. At 27 a bare apex works. The first table gives an apex mask for each.
* **One apex mask also suffices.** With up to two state-dependent old flips there are exactly five common masks, $2,41,48,67,101$. With at most one old flip a common mask covers at most five states. Across all 232 fixed old repair masks of weight at most two, none covers all eight even with state-dependent apex. A fixed pair $(m,R)$ covers at most two states.
* **The two heights can be present together in a marked tournament.** For every $d$ there is an extension with at most two old flips and a marked vertex $v$ such that $H(W)=7H(T_d)$ and $H(W-v)=H(T_d)$. The deletion mark must be allowed to move at height 31. This realizes simultaneous scalar heights. Requiring $W-v\cong T_d$ is stronger and fails at 25, 31 and 37: enumerating all bare apex masks gives no target at these states, and every eight-vertex supertournament containing $T_d$ would be one of its bare apex extensions up to relabelling.

| $h$ | $7h$ | solutions with exactly 0 / 1 / 2 flips | apex with repair $(3,6)$ except bare at 27 | repair using common apex $m=41$ |
|---:|---:|---:|---:|---:|
|25|175|0 / 15 / 90|8|40|
|27|189|2 / 30 / 144|17 (bare)|524416|
|29|203|2 / 19 / 132|100|4|
|31|217|0 / 22 / 160|49|1|
|33|231|2 / 14 / 180|90|0|
|35|245|1 / 13 / 121|45|32772|
|37|259|0 / 14 / 138|101|2048|
|39|273|1 / 16 / 141|15|1|

For the marked witnesses below, the displayed number of flips is minimal even if the deletion vertex can be freely chosen. All rows other than 31 can use the apex as the deletion mark. At 31 the choice $R=576,m=8$ makes a tournament of height 217 in which deleting 1 or 3 gives 31, while deleting the new apex gives 75. Requiring deletion of the new apex to recover the scalar 31 costs exactly three old flips. An example is $R=1153,m=113$.

| $h$ | $R$ | $m$ | one deletion vertex giving $h$ |
|---:|---:|---:|---:|
|25|33|21|7|
|27|0|17|7|
|29|0|20|7|
|31|576|8|1|
|33|0|4|7|
|35|0|101|7|
|37|16|42|7|
|39|0|71|7|

**Scope.** The universe is the eight specified labelled cores, all 128 apex orientations and all $1+21+210=232$ old repair masks per core. This is 237568 labelled trials. The radius-three run adds all 1330 three-flip masks per state. At radius two the first table contains 1257 successful labelled pairs. For each fixed bit pattern the paths are counted by splitting at the new apex: if the old vertices before the apex are $S$, their ending vertex must beat it and the starting vertex on the complement must lose to it. Empty sides are handled separately. A second subset recurrence on all eight vertices checks every successful total and every single-vertex deletion. An all-source or all-sink apex reproduces the core count in every trial.

**A simultaneous affine lift fails even allowing three old repairs per state.** Suppose the eight endpoints have masks $W_d=W_0\oplus\bigoplus_{j:\,d_j=1}D_j$ using three fixed output directions, selected by the bits of $d$. Track each legal first direction $D_0$ common to the four pairs $(0,1),(2,3),(4,5),(6,7)$. At radii one, two and three there are respectively 0, 22 and 14721 candidates. For each candidate the four even endpoints must have XOR zero, since they are the corners of a parallelogram. There are zero such completions at each radius. If every output must also have an eligible marked deletion, even the candidate first-direction count is zero at each radius. This quantifies the obstruction to transporting independent bit moves by this lift.

**Reproduction.** In this directory run the following commands. Each row gives $d,R,m,H(W-7)$ and the bitmask of all vertices $v$ with $H(W-v)=25+2d$.

~~~sh
c++ -std=c++17 -O2 seven_cube.cpp -o /tmp/seven_cube
/tmp/seven_cube > /tmp/seven_cube_hits
/tmp/seven_cube 3 > /tmp/seven_cube_hits_radius3
python3 seven_cube_lifts.py /tmp/seven_cube_hits_radius3
~~~
