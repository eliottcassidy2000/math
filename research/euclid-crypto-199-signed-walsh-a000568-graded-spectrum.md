# A000568 as a signed Walsh support spectrum

2026-12-23, cyclic reading rotation 2/223 (note 199, next 200). [Source](https://github.com/anthropics/crypto-notes/tree/main/notes/000199-ajtai-linial-optimal), tree 266c8ab85d459c18dc9a00d48548b45a16e5b413. README, intro, teams, predict, beyond, prelim, spectral, coalitions, messages, rounds, agreement, open, refs read. The paper reports Lean verification; no independent Lean build. This transfer is ordinary invariant theory and combinatorial enumeration only, not a protocol attack or improvement to the source theorem.

## Source proof mechanism

For a ±1 Boolean function, squared Walsh coefficients give a distribution with expected support size equal to total influence. Its spectral tuple lemma uses positive weights, an inductive doubling of tuple length, random restriction, and hypercontractivity; the loss quadratic in tuple length explains a square root. For graph properties, averaging the weights over vertex permutations exposes the orbit growth of a tuple. The source's other parts use predictable-list hypercontractivity, marginal-preserving couplings and a monotone product-space reduction; the later round induction uses a bounded output alphabet and iterated reduction. Here we refine the orbit approach for tournaments: the Walsh monomial action is signed, not just a permutation.

## 1. Graded dimension theorem

Let E=binom([n],2); x_ij is +1 for i→j and −1 otherwise, i<j. Extend antisymmetrically. Let H_n(z) be the Hilbert polynomial of the real invariant functions on labelled tournaments under S_n, graded by Walsh degree. For a permutation sigma with edge orbits O on unordered pairs, let epsilon_O be the product of the signs needed to rewrite ordered endpoints in increasing order after sigma on each edge in O. Then
`H_n(z)=1/n! sum_sigma product_O (1+epsilon_O z^|O|)`.
This is the trace of the Reynolds projection on the homogeneous Walsh subspace: if S is an edge support, the monomial maps to another support with a sign. Only unions of edge orbits contribute to the trace; selecting an orbit multiplies its sign. The sign is negative precisely for the antipodal orbit inside an even vertex cycle (length l/2), which interchanges endpoints on return.

In terms of a partition lambda=(l_1,...,l_c) of n, with multiplicities m_l and z_lambda=product_l l^(m_l)m_l!, the corresponding summand (divided by z_lambda) is:
* within each odd cycle of length l, (1+z^l)^((l−1)/2);
* within each even cycle of length l, (1+z^l)^((l−2)/2)(1−z^(l/2));
* for each pair of distinct cycles l_i,l_j, (1+z^lcm(l_i,l_j))^gcd(l_i,l_j).

In particular H_n(1)=A000568(n), and only odd cycle partitions contribute, recovering its ordinary Burnside formula. H_n(−1) is the trace of global converse on the invariant function space. Its value is precisely the number of self-converse tournament isomorphism classes, since converse permutes the orbit-indicator basis. Only partitions consisting of lengths 2 mod 4 with at most one 1 contribute: an odd length >1 creates a positive odd orbit; two 1s also do; an even length divisible by 4 gives a vanishing antipodal factor. On all remaining partitions every factor equals 2. This is the same signed polynomial at two distinct evaluations, not a coincidence of counts.

## 2. Individual support types and the tree dictionary

A simple graph G used as a Walsh support gives exactly one invariant direction on its S_n orbit iff every automorphism has positive total edge-reversal sign. If one has negative sign, invariance forces all Fourier coefficients in that orbit to be zero. Otherwise averaging one monomial gives a nonzero invariant vector and all coefficients follow by relabelling. Different orbits have disjoint monomial support.

For connected trees, orient all edges from one bipartition part to the other. Changing the original orientation of a named edge toggles its contributions twice in the automorphism product and does not change this character. A bipartition-preserving automorphism has sign +1; a bipartition-swapping one has sign (−1)^e where e is the number of edges. Thus every even-edge tree is allowed. An odd-edge tree is excluded exactly when its two halves cut across its central edge are isomorphic as rooted trees. To see that, a part-swapping automorphism cannot fix a vertex, must swap endpoints of the center edge, and consequently swaps its two rooted halves; conversely the exchange of isomorphic halves is a part-swapping automorphism. Doubling any m-vertex rooted tree along its root yields such a 2m-vertex tree with its central edge precisely the new one (diameter 2h+1, where h is its root height). Hence among all unrooted trees on 2m vertices exactly r_m are excluded, where r_m is the number of unlabelled rooted trees on m vertices. The surviving count is t_(2m)−r_m. For 2m+1 vertices all t_(2m+1) survive. Component permutations contribute no further obstruction: orient identical components identically, so swapping whole components preserves orientations; internal sign characters are the only tests.

Let c_(v,e) count allowed connected graph supports on v vertices and e edges. The bivariate support series is exactly
`sum_(n,k>=0) [z^k]H_n(z) u^n w^k = (1-u)^(-1) product_(v>=2,e>=1)(1-u^v w^e)^(-c_(v,e))`.
This follows from the unique multiset of connected components, including arbitrary isolated vertices. In particular c_(2,1)=0 (endpoint switch), so no single-edge components can occur.

## 3. Exact stabilization frontier, with first two arrivals

For every k>=2 put b=floor(3k/2). The coefficient h_(n,k)=[z^k]H_n(z) is stable for n>=b, and b is the **first** stable index. Every nonisolated allowed component has >=2 edges. For e_i edges it has <=e_i+1 vertices. Hence total <= k+floor(k/2). At equality an even k=2m has exactly m disjoint wedges. Odd k=2m+1 has m−1 wedges and one 3-edge tree; of the two trees on four vertices only the 3-star survives (path reversal is odd). So exactly one new direction arrives at n=b in both parities. This is a literal support stabilization independent of computing A000568.

At the preceding index n=b−1, the number of new directions (not merely cumulative dimension) is exact too. Define component defect 3e−2v=e−2+2 beta_1 for connected components. The wedge has defect zero; a 3-star has defect one; all three 4-edge trees have defect two; four of six 5-edge trees have defect three (two excluded by the rooted-half rule). The 3-cycle has defect three but is excluded by reflection. Therefore for even k>=2 the new directions at n=b−1 number 3*1[k>=4]+1[k>=6], namely one 4-edge tree or two 3-stars, with all remaining components wedges. For odd k>=3, they number 4*1[k>=5]+3*1[k>=7]+1[k>=9], from a 5-edge tree, one 4-edge tree plus one 3-star, or three 3-stars. The partitions of total defect (2 or 3 respectively) are exhaustive.

## Exact replay

Compute the cycle-type products by integer polynomial arithmetic, sum weighted by n!/z_lambda, divide each coefficient by n!. Independently enumerate every undirected labelled support for n<=6. Apply the adjacent transpositions to traverse its signed orbit; record the product sign on paths from a root, rejecting the entire orbit on any inconsistency. Accepted orbits counted by edge cardinality agree in every degree. First 13 coefficients and endpoint evaluations through n=14:
[
  {
    "n": 1,
    "coeff": [
      "1"
    ],
    "tournaments": "1",
    "self": "1"
  },
  {
    "n": 2,
    "coeff": [
      "1",
      "0"
    ],
    "tournaments": "1",
    "self": "1"
  },
  {
    "n": 3,
    "coeff": [
      "1",
      "0",
      "1",
      "0"
    ],
    "tournaments": "2",
    "self": "2"
  },
  {
    "n": 4,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "1",
      "0",
      "0"
    ],
    "tournaments": "4",
    "self": "2"
  },
  {
    "n": 5,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "4",
      "1",
      "3",
      "0",
      "1",
      "0",
      "0"
    ],
    "tournaments": "12",
    "self": "8"
  },
  {
    "n": 6,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "5",
      "10",
      "8",
      "12",
      "6",
      "4",
      "2",
      "1"
    ],
    "tournaments": "56",
    "self": "12"
  },
  {
    "n": 7,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "6",
      "22",
      "23",
      "55",
      "56",
      "85",
      "61",
      "69"
    ],
    "tournaments": "456",
    "self": "88"
  },
  {
    "n": 8,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "6",
      "26",
      "44",
      "115",
      "197",
      "390",
      "562",
      "825"
    ],
    "tournaments": "6880",
    "self": "176"
  },
  {
    "n": 9,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "6",
      "27",
      "51",
      "173",
      "360",
      "954",
      "1912",
      "4002"
    ],
    "tournaments": "191536",
    "self": "2752"
  },
  {
    "n": 10,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "6",
      "27",
      "52",
      "195",
      "486",
      "1491",
      "3837",
      "10148"
    ],
    "tournaments": "9733056",
    "self": "8784"
  },
  {
    "n": 11,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "6",
      "27",
      "52",
      "199",
      "530",
      "1837",
      "5397",
      "17097"
    ],
    "tournaments": "903753248",
    "self": "279968"
  },
  {
    "n": 12,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "6",
      "27",
      "52",
      "200",
      "538",
      "1958",
      "6251",
      "21986"
    ],
    "tournaments": "154108311168",
    "self": "1492288"
  },
  {
    "n": 13,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "6",
      "27",
      "52",
      "200",
      "539",
      "1983",
      "6529",
      "24353"
    ],
    "tournaments": "48542114686912",
    "self": "95458560"
  },
  {
    "n": 14,
    "coeff": [
      "1",
      "0",
      "1",
      "1",
      "5",
      "6",
      "27",
      "52",
      "200",
      "539",
      "1987",
      "6583",
      "25099"
    ],
    "tournaments": "28401423719122304",
    "self": "872687552"
  }
]
For n=5 there are 12 tournament classes, eight self-converse and two converse pairs, whereas n=4 has four classes, two self-converse and one pair. Degree-four support stabilizes at n=6 with five directions, degree-five at n=7 with six, degree-six at n=9 with 27, degree-seven at n=10 with 52, degree-eight at n=12 with 200. The last two arrivals are (for edge degree six) four modes at n=8 and one at n=9; for degree seven seven modes at n=9 and one at n=10. No proof of the global maximum self-converse ratio or of Chan–Pak is asserted.

## Archive and peer joins

1. [Paired tournament Walsh vanishing and toothpick repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/paired-tournament-walsh-vanishing-and-one-toothpick-repair.md): Hamilton-path expansions only retain odd-order path components. The new tree dictionary puts this inside the larger invariant space, adding every even-edge tree, not just paths. The odd-edge stars survive in general but do not occur in that Hamilton-path expansion.
2. [A000568 cycle-pointed Dynkin metagraph](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/information/a000568-cycle-pointed-divisor-dynkin-metagraph.md): previous scalar cycle recurrence now lifted to graded support traces; the two exact evaluations at +1 and −1 retain the converse distinction. 
3. [Marked Paley Frobenius Walsh dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-tournament-frobenius-walsh-dictionary.md): individual subset traces retain named masks; symmetrizing labels instead has the exact edge-support sign obstruction proved above; this does not compute a global elliptic rank.
Peer [199 cyclic-triple cut spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797990704900869) determines one specific invariant function. Our polynomial classifies all possible spectral directions, so its cut masks must lie among allowed signed support types. Next question: determine connected cyclic support counts by cycle block type and describe how triangular vs pentagonal motifs appear.
