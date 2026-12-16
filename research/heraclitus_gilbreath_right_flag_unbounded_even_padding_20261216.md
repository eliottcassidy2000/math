# Arbitrary even padding cannot bound the right-hand Gilbreath flag

Start at the exact terminal integer row `(0,0,1,0,0)`. Going backward across an output z, a predecessor increment must be +z or −z. An odd z is allowed only as +z if no earlier odd downward flag is permitted. The [parity-only obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/921987409f6517cff17350ca64dcbee64da341ea/abstract-concepts/gilbreath-centered-unit-flag-parity-run-obstruction.md) has two narrow lineages of rows with no run of four odd cells. The [zero-padding calculation](https://github.com/eliottcassidy2000/math/blob/af695f42e4dd7ff9411514151f6f2fcdfd73c95f/research/weil-gilbreath-zero-padded-flag-forced-triangular-growth.md) gives unbounded triangular growth on the right lineage when the even padding is identically zero. There is an unconditional **linear lower bound in that same parity lineage** even with arbitrary nonnegative even padding.

## Only the first two suffix coordinates are needed

In row d write the three rightmost entries (a_d,b_d,c_d). Then (a_d) is always odd, (b_dequiv d mod  2), and (a_0=1,b_0=0). Let (e_{d+1}) be the last even padding value of the new row. The two increments crossing (a_d,b_d) say:
```
a_(d+1) = e_(d+1) + a_d,
b_(d+1) = a_(d+1) ± b_d, with + compulsory when b_d is odd.
```
In particular (a_d) is nondecreasing. For even d, if the next step adds (b_d), then the step after that adds the new odd (b_{d+1}), so (b_{d+2}ge b_d+2). If the next step instead subtracts (b_d), nonnegativity forces (a_{d+1}ge b_d+1) (odd vs even). The mandatory addition in the following step gives
```
b_(d+2) = a_(d+2) + a_(d+1) − b_d ≥ b_d + 2.
```
Therefore (b_{2j}ge2j) at every even depth, and at odd depth d either (b_dge d) by addition, or (a_dge d) by the condition permitting subtraction. **Every depth-d row has a value at least d among its first two suffix entries.** No finite cap B can support this right-hand lineage through depth (B+1), regardless of what happens in the entire even strip or at the last suffix entry. The lower bound on those two coordinates is sharp: in the zero-padding construction (a_d=1,b_d=d) (the third coordinate is larger for d≥2).

There is also a direct answer to the single-positive-column question. Whenever the old strip is identically zero, all entries of the new strip must be equal: their neighboring differences are zero. Thus a first nonzero strip switches on *every* station of that row, at least three at the first possible depth. More strongly, the recurrence rules out any bounded right-lineage lift even allowing arbitrary numbers of positive padding stations.

## Reflection is still a separate case

If every even padding cell is at most 2, the reflected lineage cannot get through depth two. Read from the reflected end so odd increments now have negative sign. The first suffix entry must stay odd and nonnegative after the initial even pad; its update is (a_{d+1}=e_{d+1}-a_d), hence necessarily (e_{d+1}=2,a_{d+1}=1). Starting from (b_0=c_0=0) this forces (b_1=c_1=1), then (b_2=0,c_2=-1), impossible. This argument does not treat larger even padding in the reflected orientation.

The obstruction is for two named parity lineages (the all-depth linear result only for the right one). It neither bounds all integer lifts of the crop nor certifies a Gilbreath prime-wall entry.
