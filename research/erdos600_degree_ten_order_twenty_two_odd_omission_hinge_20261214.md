# Order 22: degree ten cannot block a single insertion

**Result for the actual graph problem.** If every edge of a graph lies in exactly one triangle and the graph blocks every single insertion at cap two, then any component containing a vertex of degree at least ten has order at least **23**. This advances the degree-ten branch past the [order-21 result](https://github.com/eliottcassidy2000/math/blob/c1139b556c0d187525fd9cae119ad92c084565a3/research/erdos600_same_order_gain_through_twenty_one_contact_matching_20261214.md). It does not settle the degree-eight branch at order 22 or the asymptotic Erdős #600 question.

Use the [exterior page graph](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md) at a root. For degree at least 12 we have at most nine exterior vertices, and the general page-edge bound gives \(d(d-2)\le (9-2)\lfloor 9^2/4\rfloor/2=70<120\). Thus only degree ten is new. Pad its exterior to eleven with empty words. The five coordinates are the five matched pairs in the root's link. Each exterior word includes at most one contact per coordinate; each individual endpoint's contacts are matched and therefore even. Each of the four patterns on two coordinates occurs at least twice, since otherwise the two specified endpoints would be a legal insertion. In particular each coordinate is present in at least eight words.

Write \(M_i\) for the exterior positions missing coordinate \(i\). Its size is odd (the two endpoint populations are even) and is at most three. The two-coordinate quota gives \(|M_i\cup M_j|\le3\). Thus either all five \(M_i\) are singletons or some \(M_i\) is a triple that contains every \(M_j\). This is where the extra exterior vertex changes the even omission law at order 21.

## The full-word spectral screen

Let \(F\) be the number of full words, \(L\) the sum of contact counts of all other words, and \(E\) the number of full–full page edges. Counting the five partners of each full word shows \(E\ge(5F-L)/2\). The [five-bit folded-cube bound](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/research/erdos600_degree_ten_order_twenty_one_folded_cube_20261214.md) gives \(E\le F/2+F^2/8\), including repeated words. Indeed the full-to-full moves flip four coordinates, the parity components have 16 vertices and nonconstant upper eigenvalue 1, and each move between repeated word classes is a matching; sum the spectral bound over multiplicity layers and parity components.

- If one omission set is a triple, exactly three words are not full, so \(F=8,\ L\le12\) and \(E\ge14>12\).
- Otherwise the total number of missing entries is five, so \(L=5(11-F)-5\) and \(E\ge5F-25\). For integer \(7\le F\le10\) this exceeds \(F/2+F^2/8\): the difference is positive at 7 and is increasing throughout the interval. Since the union of five singletons has size at most five, \(F=6\) is the only case left, with each of the five partial words missing a different coordinate.

## The six full words cannot carry ten mutually exclusive marks

Each coordinate now appears in ten words. Each endpoint has at least four contacts because it must appear twice with each endpoint of any other coordinate. Evenness therefore splits it into a low end with four contacts and a high end with six. Every occurrence of a low end has to be full: for each other coordinate, the four occurrences must include two at each of its endpoints. Hence each of the five partial words uses only high ends, and each high end occurs in four partial words and two full words.

Now project the six full words on any pair of coordinates. The three patterns involving at least one low end must each occur twice, all in those six rows. Thus high–high never occurs in a full word. There can be at most six high incidences in six full words, but there are exactly ten. This contradiction is independent of a simultaneous matching search.

The [marked binary matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) provides the right distinction here: a missing-coordinate support and an endpoint assignment are different reads. The support union and spectral capacity leave one shape, and the endpoint quotas alone rule out its assignments.
