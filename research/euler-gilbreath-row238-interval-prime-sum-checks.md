# Row 238: replace abstract parity probes by interval sums of prime sites

The [joint height fiber](euler-gilbreath-row238-two-height-pins-coarse-joint-fiber.md) has only eight local histories. The three complementary changes in half-gaps occur at (132,133), (137,138), and (139,140). Integrate half-gaps by P[j+1]=P[j]+2q[j]. In the whole pinned local window the only variable prime sites are 133,138,140, with exact values
```
P[133] = 191904277 + 4a
P[138] = 191904367 + 4b
P[140] = 191904409 + 4c
```
Here P[0]=191901781 in the full cone, and f=(1-a)(b xor c). These numbers follow by accumulating the baseline from the forced left endpoint P[116]=191903893. Every two-gap change integrates to zero beyond its middle site.

For a contiguous range I take the unweighted sum of the site values mod 8, subtract its all-low baseline mod 8, and divide its representative 0 or 4 by 4. This returns the XOR of the marked sites inside I. Three explicit intervals:
```
I           baseline mod 8  check
[133,138]   6               a xor b
[138,140]   3               b xor c
[133,140]   2               a xor b xor c
```
The actual history has (a,b,c)=(0,0,1), so the three residues are (6,7,6). The missing non-coordinate check a xor c cannot come from a single unweighted contiguous sum: every interval hitting both outer marks hits the middle. A disconnected two-site sum would suffice.

## Exact price of contiguity

Allow each of the three displayed interval sums once, in addition to the original six physical half-gap reads and two height reads. Treat each newly gathered aggregate as one separate report, not as arithmetic on the previous noisy reports. The exact fixed cost for required opposite-output distance 1 through 6 is 1,2,4,5,8,10. Distance 7 is impossible; the difference in the a-direction has weight only six. The exact worst-case adaptive costs:
```
lies=0, erasures=0..5: 1,2,4,5,7,8
lies=1, erasures=0..3: 4,5,7,9
lies=2, erasures=0..1: 8,10
```
Thus two lies still cost eight. Two lies and one erasure cost ten (versus nine if all four affine checks are available), and three lies are not correctable. The constraint is one read of each induced new check, not unlimited repetition by shifting interval endpoints.

## Replay

Use the standalone solver in [the checksum note](euler-gilbreath-row238-xor-checksum-two-lies.md), changing the final lines to:
```python
aug = bank + (A^B, B^C, A^B^C)
for l in range(3):
    print([solve(aug,l,e) for e in range(6-2*l)])
```
I evaluated the equivalent mask recurrence and independently enumerated all 2^11 fixed subsets. The physical interval-sum model assumes independent access to the sums of the true indexed sites; it neither derives those observations from the eight-prime coarse sieve alone nor establishes prime adjacency.
