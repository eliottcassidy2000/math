# An exact half-gain repair across all three progression joins

This builds on [the one-third one-join repair](https://github.com/eliottcassidy2000/each-problem/commit/f1468301083cf4bf7952cb45d7238248b8046629). The gain is **one half at the same order** in an explicit near-quadratic family. This is a host theorem, not a comparison of unrestricted extremizers for Erdős #600.

A cyclic tripartite triangle has offsets a on AB, b on BC, c on AC with a+b=c. Begin with the respective low-tag sets {0,1}, {0,2}, {0,3}. The two tag triangles are (0,0,0) and (1,2,3). Add one tag to each join, respectively −2, 3 and 1. The full equation list is

    (0,0,0)  (1,2,3)                      original pages
    (−2,2,0)  (0,3,3)  (1,0,1)            exactly one new join
    (−2,3,1)                               all three joins new

Every old tag occurs in its original page and one middle page. Every new tag occurs in a middle page and in the last page. So all old and new edges have exactly two pages in the extension. The all-new triangle is useful: it supplies a second page without consuming another old edge.

For exact transport, let S be a three-term-progression-free set of nonnegative integers. On three parts indexed by Z/N, with N>40(1+max S), use offsets 10s+a and 10s+b on AB and BC and 20s+c on AC, for s∈S. An actual triangle gives 10(s_1+s_2−2s_3)=c−a−b as integers, since the modulus exceeds the difference. The right side has magnitude less than 10, so both sides vanish, AP-freeness forces equal high tags, and the six rows above apply. For each permitted low-tag triangle and any one of its edges the third vertex is unique. The old graph has 6N|S| edges; the extended one has 9N|S| on the same vertices. Behrend sets give the near-quadratic sizes along this family.

An insertion-only repair in just one join of an equally populated cap-one tripartite host gains at most a third of the original edge count: each new edge needs one old edge in each other join for a page, and each old edge can be charged only once. The one-join construction attains that ceiling. The half-gain above uses three joins and does not assert a ceiling for arbitrary repairs.

The useful operator is an overlap ledger, not the number six: [signed incidence factorizations](https://github.com/eliottcassidy2000/math/commit/417fed25b89700d6dbe94836479657899c9dcd14), the [common marked phase](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), and [three-edge path terms in quartic profiles](./kaczynski_quartic_edit_bands_exact_envelope_20261212.md) likewise keep joint interactions separately from marginals. The next target is a comparable repair available in an unrestricted extremizer.
