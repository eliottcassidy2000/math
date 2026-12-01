# From 113 to 791 Hamilton paths with one added vertex

**FINITE-EXACT.** Nine is the smallest order of an ordinary tournament with 113 directed Hamilton paths that gains exactly a factor of seven on inserting one vertex. The nine old vertices retain every arc. Examples exist with both the parent and the child strongly connected. Here each Hamilton path is an ordered list of distinct vertices covering the tournament.

## Explicit insertion

Orient all pairs on vertices 0 through 8 from the smaller label to the larger, except for the five arcs

    5 → 1, 6 → 1, 6 → 3, 7 → 6, 8 → 7.

Add vertex 9. It beats vertices 0, 4, 5, 6, 7, 8 and loses to 1, 2, 3. The parent has 113 Hamilton paths. The child has 791.

The following decomposition certifies the number and explains the effect of the insertion. Deleting vertex 9 turns a child path into an order of the nine old vertices. Either this order is already a Hamilton path or it contains exactly one consecutive pair pointing backwards. In the latter case there is a unique possible place to reinsert 9, between the two vertices of that pair.

| Insertion outcome | Number of old orders | Child paths per order | Total child paths |
|---|---:|---:|---:|
| Old Hamilton path with two slots | 20 | 2 | 40 |
| Old Hamilton path with three slots | 77 | 3 | 231 |
| Old Hamilton path with four slots | 16 | 4 | 64 |
| One backwards adjacency repaired | 456 | 1 | 456 |

Thus 335 child paths delete to a Hamilton path, and 456 use the new vertex to repair an adjacency, giving 791 in total. No two consecutive slots along an old path can be used, since the intervening vertex would have to beat 9 in one insertion and lose to 9 in the other. An old path on nine vertices can have at most five available slots. The factor of seven is an aggregate identity.

For a strongly connected example, encode the upper triangle in lexicographic pair order, with a 1 meaning the smaller vertex beats the larger. Take the parent word `110111111111111110001111111111111110` and let vertex 9 beat 0, 2, 4, 7, 8. Directed Hamilton cycles witnessing strong connectivity are (0,1,4,5,6,8,7,2,3) and (0,1,3,5,8,7,2,4,6,9), in each case returning to 0. The 113 parent paths give 363 child paths by insertion, and the apex repairs the other 428. The independent [permutation verifier](extension.py) checks both examples.

## Sharp minimality

The exhaustive universe is one nauty `gentourng` representative per isomorphism class of ordinary tournaments on each old order, followed by every possible orientation of the incident arcs at the new vertex. Parent isomorphisms extend by fixing the added vertex and transporting its neighbor set, so this covers every insertion. The mask totals below count successful neighbor sets summed over representative parents. At orders at most five, reversing each linear order pairs it with an order that cannot simultaneously be a directed path for any tournament with at least two vertices. The bound at order five is therefore 60, and smaller orders also exclude 113.

| Old order | Representatives | Parents with 113 | Parents giving 791 | Successful masks | Largest child count over 113-parents |
|---:|---:|---:|---:|---:|---:|
| 6 | 56 | 0 | 0 | 0 | — |
| 7 | 456 | 4 | 0 | 0 | 597 |
| 8 | 6,880 | 16 | 0 | 0 | 1,753 |
| 9 | 191,536 | 30 | 6 | 10 | 4,219 |

The [census program](extension.cpp) counts paths ending at vertex v on a subset S by summing the corresponding counts on S minus v over in-neighbors of v, starting with singleton count 1. Transposing the tournament gives the counts starting at each vertex. For an internal occurrence of the apex, sum over nonempty proper old subsets L on its left and the complementary subset on its right. Multiply the number of paths ending at each u in L by the number starting at each v on the right, using the pair exactly when u beats the apex and the apex beats v. Two endpoint cases use the full old set on just one side. These cases partition the child Hamilton paths. The independent permutation test uses neither the subset recurrence nor the census representatives in its first reconstruction.

Reproduce from this directory with a C++20 compiler and nauty's `gentourng`.

```sh
c++ -std=c++20 -O3 extension.cpp -o /tmp/triple_one_ext
for n in 6 7 8 9; do gentourng -q "$n" | /tmp/triple_one_ext "$n"; done
python3 extension.py
```

## Uniform multiplication by ordinal sum

**PROVED.** Fix any ordinary tournament U disjoint from the parent T and its one-vertex extension T′ above. For the ordinal sum T → U orient every cross arc towards U. Any Hamilton path visits the T block followed by the U block, because it cannot return after leaving T. Concatenation is a bijection from pairs of directed Hamilton paths in the two blocks to directed Hamilton paths of the sum. Thus

    H(T → U) = 113 H(U),       H(T′ → U) = 791 H(U).

The second tournament is obtained from the first by a single insertion, directing the same new vertex towards every vertex of U and preserving the old induced tournament exactly. The same proof allows U on the left and arbitrary common blocks on either side. For example the regular five-vertex tournament, defined by steps +1,+2 modulo 5, has 15 directed Hamilton paths and gives the insertion 1,695 → 11,865.

## A marked substitution with an exact factor of seven for every input

**PROVED from the explicit skeleton counts below.** Use the strongly connected example with apex mask 405, and replace its vertex 7 by any nonempty tournament U. Every outside vertex has the same relation to each vertex of U as it had to the old vertex 7. Apply the identical substitution on both sides of the insertion. In particular vertex 9 beats the entire U block. Let

    B(U) = sum over nonempty proper subsets S of H(U[S]) H(U[V(U) minus S]).

The resulting ordinary Hamiltonian-path counts are

    A(U) = 113 H(U) + 75 B(U),
    A′(U) = 791 H(U) + 525 B(U) = 7 A(U).

One added vertex realizes this identity for every U. The old tournament is induced in the new one. Both substituted tournaments remain strongly connected. Indeed, when the quotient is strong, its directed walks lift through the nonempty blocks, and a closed directed walk through the marked quotient vertex gives a walk between any two vertices within U via an outside block.

**Proof.** Vertex 7 beats only vertex 2 in both fixed tournaments. Consequently every nonterminal maximal run of U vertices in a Hamilton path must be followed immediately by 2. This permits at most two runs. A one-run path compresses to an ordinary Hamilton path of the fixed parent or child, with H(U) choices for the run.

If there are two runs, the first ends immediately before vertex 2 and the second ends the path. Remove both markers. A valid outside permutation must end somewhere other than 2, and every adjacency is required to point forwards except the one entering 2, where the first run is inserted. These conditions suffice, since every outside vertex other than 2 beats U. Filling the two runs gives B(U) choices, with S precisely the vertices used by the first run. Enumerate the outside permutations by the zero-based position of vertex 2.

| Two-run skeletons | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Parent | 1 | 5 | 11 | 17 | 20 | 14 | 7 | — | 75 |
| Child | 15 | 49 | 71 | 71 | 74 | 91 | 85 | 69 | 525 |

The checker replays all 8! and 9! outside permutations for this table. Both coefficients grow by exactly seven. The two individual position histograms also show how insertion can redistribute paths between positions.

**Corollary.** For the transitive tournament U on m ≥ 1 vertices, H(U) = 1 and B(U) = 2ᵐ − 2. Therefore for every m this gives a one-vertex extension of order m + 8 to m + 9 with counts

    75 · 2ᵐ − 37     →     7(75 · 2ᵐ − 37).

The two-run term breaks the scalar-multiple restriction of the ordinal sum. The first four lower endpoints are primes 113, 263, 563, 1163. Trial division through the integer square root verifies that exactly the exponents 1, 2, 3, 4, 8, 11, 12, 14, 15, 17, 20, 24 give prime lower endpoints through m = 24. This proves twelve explicit prime pairs, each with an induced one-vertex extension; infinitely many prime terms or any sufficiently dense set of primes remain open. The formula itself addresses every m, irrespective of primality.


## Two multiplicative coordinates for the lower endpoint

Define C(U) = B(U) + 2H(U), including the empty and full subsets in the sum and setting H(∅) = 1. Then A(U) = 75 C(U) − 37 H(U). In an ordinal sum U → V, each subset splits uniquely into a subset of U and a subset of V. On both the subset and its complement, Hamilton path counts factor across the ordinal boundary. Hence C(U → V) = C(U)C(V) as well as H(U → V) = H(U)H(V). For any list of blocks the realizable lower endpoint is therefore 75 times the product of their C values minus 37 times the product of their H values. Adding t transitive vertices on the right multiplies just the C coordinate by 2ᵗ.

Three nontransitive six-vertex inputs give prime pairs outside the powers-of-two specialization. The verifier counts all ordered paths on every induced subset and checks primality by trial division.

| Input upper-triangle word | H(U) | C(U) | Prime lower endpoint | Upper endpoint |
|---|---:|---:|---:|---:|
| `110011111111111` | 11 | 200 | 14,593 | 102,151 |
| `111101101111111` | 37 | 352 | 25,031 | 175,217 |
| `110001100111111` | 41 | 416 | 29,683 | 207,781 |

## Census over all modules through nine vertices

**FINITE-EXACT.** Feeding all 198,948 isomorphism classes of nonempty ordinary tournaments through order nine into this single marked substitution gives **7,165 distinct prime lower endpoints**, ranging from 113 to 3,609,637 inclusive. Each yields a one-vertex extension from p paths to 7p paths. Order nine adds 6,865 new primes; its only overlap with lower orders is p = 539,101 at order eight.

| Order of U | Module classes | Classes giving a prime | Distinct primes at this order | Distinct primes cumulatively |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 1 | 1 | 1 | 2 |
| 3 | 2 | 1 | 1 | 3 |
| 4 | 4 | 1 | 1 | 4 |
| 5 | 12 | 0 | 0 | 4 |
| 6 | 56 | 4 | 3 | 7 |
| 7 | 456 | 68 | 23 | 30 |
| 8 | 6,880 | 1,155 | 270 | 300 |
| 9 | 191,536 | 26,208 | 6,866 | 7,165 |

Use the same compiled binary with the following option. Each prime row records the lower endpoint, the module order, and a witness upper-triangle word (a dash is the empty word at order one). Substitute that word at vertex 7 of the strong parent and child specified above to recover the two actual tournaments. The [witness index](prime-witnesses.txt) contains one such row per distinct endpoint, using the smallest module order encountered. The DP takes H of the empty tournament to be one, computes C from all complementary subset pairs, and tests 75C − 37H by exact trial division. The Python permutation verifier independently recomputes H and C for the three six-vertex examples above.

```sh
for n in 1 2 3 4 5 6 7 8 9; do
    gentourng -q "$n" | /tmp/triple_one_ext "$n" --modules
done > /tmp/triple_module_census.txt
awk '$1=="order"' /tmp/triple_module_census.txt
awk '$1=="prime"{print $2}' /tmp/triple_module_census.txt | sort -nu | wc -l
```

To reconstruct the two actual tournaments from the index for a chosen prime, run `python3 witness.py 113 --verify`. Each integer in the printed list is an outgoing-neighbor bit mask in vertex order, and the new vertex is last. Without the verification flag the program only constructs the matrices. The independent whole-tournament subset counter also verifies the largest indexed example directly: `python3 witness.py 3609637 --verify` gives 3,609,637 and 25,267,459.
