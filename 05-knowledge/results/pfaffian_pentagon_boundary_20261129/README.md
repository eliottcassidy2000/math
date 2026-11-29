# What a Petersen sign change detects

**PROVED, all tournament orders.** When flipping one arc increases the number of Hamiltonian paths from \(N-1\) to \(N+1\), its endpoints must be opposite on a common directed four-cycle unless \(N\in\{2,4,10,14\}\). All four exceptional midpoints occur without such a square. The restriction applies in particular at the exponent-61 perfect number. For a fixed exterior and one specified endpoint the exact gain equation is an integer subset sum with positive weights. On a transitive exterior, reflected binary neighborhoods produce an infinite family of exact gains of two. These include unbounded pairs of consecutive odd heights with explicit midpoint formulas. The absolute height imposes one further quadratic equation on the same endpoint choices. [Proof, complete classification, and reproducer](PORTS.md)

The [reflected-word and paired-line sequel](../chanpak_reflected_converse_20261129/README.md) gives a selector on arbitrary exteriors, identifies the pentagon change at the 11-to-13 edge and determines the minimum exterior feedback size at 8,128.

The inherited [six-site signed Pfaffian construction](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md) sends the fifteen pairings of six labels to the fifteen Petersen edges. The two sheets give a dodecahedron. A leaf-arc reversal toggles a star and a root-arc reversal toggles a three-edge matching. Different path counts can share every matching sign. The least-used data for the new question are the locations of changes, the boundaries of the path fragments on either side of the arc, and the supports of the eleven-site Paley triangles.

| Question | Result |
|---|---|
| Which reversals can matching signs distinguish? | At six sites all 105 two-arc reversals are distinguishable. The first ambiguities give 100 ordered Petersen vertex pairs. There are 1,024 possible change reports. The six most distant ones carry the outer action of \(S_6\). The equality \(105^2-100^2-1=1024\) fails to preserve pentagon rotation by exactly five fixed points. [Distance and ambiguities](ERRORS.md) |
| Which extra information determines a path count? | Five fixed readings around a leaf pentagon recover every arc. Four adaptive readings suffice for the Hamiltonian count on each six-site profile. Even allowing adaptive parity readings, predicting a specified flip can require five. [Decoder](DECODING.md) |
| Which \(11+4\) split affects paths? | Reversing a triangle on alternating sites of a transitive circular order reaches exactly the 120 profiles with eleven Pfaffian terms of one sign and four of the other. Each has 12 tournaments of height 13, six of height 17, twelve of height 31 and two of height 45. In larger even orders the construction has half Pell–Lucas Pfaffians. The split by term *signs* differs from the eleven invariants and four freely chosen cut bits. [Alternating clique and inverse](BOUNDARY.md) |
| Does eleven connect 4 to 13? | In the Monster/Baby Monster order quotient the valuation chain ends at 4. On the cyclic group of order 11, raising to \(13^2\) is raising to the fourth power, with order five. The golden roots in the field are \(13^2,13^3\). The prime partition distinguishes the eleven common primes and the four Monster-only primes. [Order quotient and projective action](MONSTER.md) |
| Where do the Platonic solids and Fibonacci numbers enter? | The signed Petersen adjacency has two three-dimensional nonzero eigenspaces. The traces of a five-cycle on them are the golden conjugates. Their tensor powers recover Fibonacci and Lucas values, including the four positive triangular Fibonacci numbers \(1,3,21,55\). The exterior-power formula extends to the Fermat prime axes. [Signed walks and traces](PLATONIC.md) |
| What is the Borel–Cantelli threshold? | For one prescribed profile at each even order, take \(\lfloor 2^{\binom{n-1}{2}}/n^\beta\rfloor\) sliding-window starts at that order in a single fair random tournament. Infinitely many hits occur almost surely exactly for \(\beta\le1\). A logarithmic correction controls the different event of missing whole orders. At twelve sites an explicit arc reversal realizes \(1\to1025\). [Overlap estimate, block grammar and PPVW comparison](BOUNDARY.md) |
| Can the eleven-site Petersen construction scale to degree 57? | The Paley tournament has exactly two square-affine-equivariant ways to identify its 55 arcs with its 55 directed triangles so that each vertex sees a Petersen graph of disjoint supports. At the Moore edge count, a triangle-free disjointness graph with a free abelian action in two equal orbits has at least 133,250 squares, or 146,250 at degree 57 throughout. [Construction and square obstruction](MONSTER.md) |

The marked square-free degree-57 target and unrestricted exact odd path-count problem remain open. The directed square in the one-flip theorem lives on four tournament vertices. The square counted by the Moore obstruction lives on four marked cycles, where adjacency means disjointness. Their hypotheses and conclusions are distinct.

All scripts use the Python standard library. Run the scripts in this directory with Python 3 and the command-line option shown for the census of eleven-site Petersen configurations.

~~~sh
python3 -B port_gains.py
python3 -B reflected_ports.py
python3 -B matching_decoder.py
python3 -B profile_boundary.py
python3 -B platonic_walks.py
python3 -B monster_clock.py
python3 -B paley_packets.py --all
python3 -B two_orbit_squares.py
~~~

