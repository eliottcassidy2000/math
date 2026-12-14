# Completing the 73–151 exponent rectangle

For g=73^a·151^b, with no equality of a,b required, the three- and four-hop optimum is
```
(m+1)/2 − ceil((8a + 10b + 240ab)/6).
```
This includes pure powers and the trivial empty quotient. No additional mixed certificate is needed.

Use [Euler's diagonal absorptions](https://github.com/eliottcassidy2000/abstract-structures/commit/d47cf99bccd808acb658541240409427adbe16f9) at i≤min(a,b), and use ordinary mixed unit packets at every remaining mixed stratum. This consumes only paired pure strata. What remains is a consecutive run of pure layers at one prime. Their orbit counts are 8 (73) and 10 (151). The local doubling order grows immediately, so [the antipodal transport rule](https://github.com/eliottcassidy2000/math/commit/5ef83226325351bea39402f26e2e574542fe8bf2) purchases any lower orbit with any high pair. Thus every three leftover layers pack exactly; leave a residual block of zero, one or two pure layers.

- For one order-73 layer, take (3,15,18) and (13,50,63) modulo 73 (the corresponding order-511 triples divided by 7). For one order-151 layer take (1,5,6), (7,15,22), (17,46,63) mod 151. These cover all but two and one orbits respectively.
- For two layers, use any one of the above triples in the lower layer. At 73, the four high pairs buy four of the remaining five lower orbits, leaving one; at 151, the five high pairs buy five of the remaining seven, leaving two. This realizes floor(16/3) and floor(20/3), respectively. At a higher pure order the same template lifts by selecting two unit representatives and computing their sum as the third.

The 151 finite checks can be replayed by taking the least positive residue of each doubling orbit. The representatives are 1,3,5,7,11,15,17,23,35,37, and the nine given terms occupy all but the class of 37. The 73 representatives of the six given terms are distinct by the order-511 replay. The remaining O mod 3 uncovered orbits arise solely at the end of the longer rail. The [global route charge bound](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) is therefore attained. In particular perfect coverage occurs iff a≡b mod 3, although diagonal absorption alone consumes equally many pure layers from each prime.
