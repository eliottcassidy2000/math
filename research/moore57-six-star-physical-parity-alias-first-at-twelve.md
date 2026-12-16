# A physical six-star parity trade needs twelve packets on the other shore

Extend the [six-by-nine obstruction](https://github.com/eliottcassidy2000/math/blob/c5841e29b23b58dbd802cdeea06407249be674e3/research/moore57-six-by-nine-parity-trade-latin-obstruction.md). If one changed shore is the six K6 star packets, a degree-preserving trade that is invisible in pooled parity but visible over the integers needs **at least twelve changed packets on the other shore**. The twelve is attained in the abstract linear five-block model with legal binary adjacency before and after and the relevant four-cycle exclusions. No completion of a Moore graph is asserted.

## The common exceptional anchor set

Every changed opposite packet transfers one edge between two of the stars. In either graph it touches at most one star: any two stars share an anchor. For a fixed opposite anchor, the packets containing it that are lost at a given star are at most one; otherwise two old neighbors would share an anchor and form a four-cycle. The same holds for gains. Therefore the integer coverage difference at each star is in {−1,0,1}.

Invariance of pooled parity forces the six coverage differences at any anchor to have parity either all zero or all one: the six-star incidence has binary kernel exactly the all-one line. At an all-zero anchor the differences are literally zero; at an all-one anchor each difference is ±1 and the three transfers there use all six stars exactly once. Call this latter anchor set B. It is nonempty for a parity-only ambiguity. Since every star's old and new degrees agree, each has the same number of gains and losses on B. Write |B|=2t.

If a star loses and gains s packets, each of its two coverage sets consists of 5s anchors, and their intersection has size 5s−t. There are s² lost/gained block pairs, each meeting in at most one anchor. Thus
```
5s−t ≤ s².
```
In particular s=2 or 3 needs t≥6. In contrast s=1 forces t=4 or 5, since those two blocks intersect in at most one anchor.

## No trade below twelve

If any star has s=1, no star can have s=2 or 3 by the shared t constraint. Also there cannot be three stars with s=1. Indeed, their binary difference rows each have weight two and give the same opposite incidence syndrome. Two such rows must coincide: otherwise their XOR would be a nonzero binary dependence among at most four opposite packets. A binary dependence among linear five-blocks needs at least six packets, since all five points of any one block must each be shared with a different other block. But a transfer column touches only two stars, so three such rows cannot coincide.

Thus if any star has s=1, the sum of the six s-values is at least 18 with two such stars, or 21 with just one. Otherwise all six s-values are at least two, giving a sum of at least twelve. The sum counts the changed opposite packets exactly once. At twelve every star has s=2. In that boundary case any two distinct binary transfer rows share at most one packet, because differing weight-four rows with more overlap would again give a dependence on fewer than six. Equal rows must be an isolated pair of stars connected by four transfers. Hence the unordered transfer graph at twelve is either the simple 4-regular graph on six stars (K6 minus a perfect matching), or three disjoint four-edge bundles.

## An explicit twelve-packet example for the three-bundle case

Pair the six stars into three bundles. On the opposite shore take three groups of four blocks, with indices in Z/4. Use 16 common anchors labeled (i,j); put (i,j) in block i of group 0, block j of group 1, and block i+j of group 2. This gives four anchors per block and exactly one intersection for any two blocks from different groups. Inside each group split the four blocks into two of each transfer direction and add two private pair anchors that match a block of each direction. Now every block has five anchors, and every two blocks meet at most once. Blocks of the same direction within a group are disjoint.

Before and after the trade, each block touches exactly the appropriate one of the two stars in its group. Each star has two such neighbors in both graphs. Neither version makes a four-cycle through a left anchor (a right block touches only one star) or through a right anchor (the two blocks at any star are disjoint). Each of the sixteen common anchors sees three transfers on disjoint star pairs, giving the all-one parity syndrome; each private pair anchor sees opposite transfers and gives zero. The pooled parity therefore vanishes, while at a common anchor the integer difference is nonzero: the left edge labels linking two positive transfer signs show value +2, and those linking two negative signs show −2.

So twelve is sharp for the stated abstract physical restrictions. The full packet census, support-cycle attachments of the opposite blocks, and other Moore equations are not imposed by this example.

## The twelve-packet boundary has only the three-bundle transfer pattern

The simple K6-minus-matching candidate is impossible. Its vertices have three groups of two, and every all-odd anchor supplies a perfect matching on those six stars. The graph K_(2,2,2) has exactly eight perfect matchings: each uses one edge between every pair of groups, and independently choosing the endpoint in each group for one of its two incident group-pairs fixes it. No matching can be used by two anchors, because its three right packet blocks would then meet more than once in pairs. But s=2 forces t≥6, so there are at least twelve all-odd anchors. Thus only the three four-edge bundles survive at twelve.

In the bundle case each all-odd anchor uses exactly one block from each of the three groups of four. Its three choices form a partial Latin table: any two choices appear together at most once. This gives at most sixteen such anchors. Their number is even and at least twelve, so it is 12, 14, or 16. They are the only contributors to the integer pooled difference. At each such anchor there are three positive and three negative transfer signs; exactly six K6 edge labels join equal signs, giving three entries +2 and three −2. Thus the exact possible footprints in this local model are **72, 84, and 96 changed entries**.

All three occur. For 16 use the complete table in the construction above, filling one matching of opposite-direction private anchors per group. For 14 remove two triples that differ in all three coordinates (for instance (0,0,0) and (1,1,2) in the cyclic table), and choose their two labels in every group to have opposite directions. In each group the two removed labels need two private pair anchors apiece, the two retained labels one apiece. Within K2,2 on the two directions, use three edges, omitting the edge between the two labels of required degree one. Then every block has five anchors. For 12 use the XOR table on F2² and remove a transversal: take (i,Mi,i+Mi) for an invertible order-three map M with I+M invertible. Every label loses one triple and requires two private pair anchors; use all of K2,2 in each group. These constructions have no repeated pair of blocks at anchors and the same no-four-cycle verification as the original example. None is asserted to extend to a full equality layout.
