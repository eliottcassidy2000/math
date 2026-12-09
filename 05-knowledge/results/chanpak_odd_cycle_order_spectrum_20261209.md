# Odd-cycle packings and the Chan–Pak order spectrum

**Status:** exact reformulation and order bounds; a prime and seven-times-prime reduction; a positive-density obstruction to the single-hub proof strategy. No eventual Chan–Pak coverage theorem.

## Rings and complete orientations

For a tournament T let H(T) count oriented Hamiltonian paths. The [Grinberg–Stanley odd-cycle identity](https://math.mit.edu/~rstan/transparencies/iceca.pdf#page=67) reads

    H(T) = sum over vertex-disjoint collections P of directed odd cycles of 2^|P|.

Only lengths 3,5,7,... enter; the empty collection gives 1. An individual ring has the odd-cycle degree-two Moore geometry. But the ambient tournament has an arc on every unordered pair, not degree two. Equivalently, take the independent-set partition function at activity 2 on the intersection graph of all directed odd cycles. Merely recording how many cycles of each length exist is insufficient: the overlap condition matters. The underlying cycles cannot simply be placed as abstract independent rings in a tournament without accounting for chords and cross cycles. This is the ordinary-tournament version of the distinction in [Petersen counts](petersen_pollock_chanpak_20261208/THREE-COUNTS.md) between cycles and disjoint cycle packings.

A two-variable refinement counts tuples by number of cycles and vertices occupied; it factors over strong components. The cyclic triangle packing number is its maximal number of cycles: each longer cycle's vertex set contains a directed triangle, since a triangle-free tournament is transitive. Thus if there are k disjoint cycles, H(T) >= 3^k by restricting to their subcollections. If no two triangles are disjoint, the formula instead collapses to H(T)=1+2 sum_l c_l(T) over odd lengths l. In that case it is exactly an odd-cycle total without any corrections for coexistence.

## Which tournament orders embody a total?

Write S(m) for strong tournament orders realizing m, and allow a one-vertex strong component for value 1. Any tournament is a transitive sequence of its strong components, and H is the product of the component values. This is also the odd-cycle packing factorization, as no ring crosses components.

Define the core order spectrum of m by taking all sums n_1+...+n_t, with n_i in S(m_i) and m=product m_i, m_i>1. These are exactly the orders of witnesses without singleton components; for m=1 the empty core is allowed. If the spectrum is nonempty, the ordinary order spectrum is every order at least its minimum (and at least one), via singleton padding. Thus for any fixed target there can be arbitrarily large underlying complete graphs, but not arbitrarily large strongly connected orientations of that same target.

[Busch, Corollary 1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf#page=4) gives h_min(n) exactly for strong tournaments: 3*5^((n-3)/3) for n≡0 mod 3, 5^((n-1)/3) for n≡1, and 9*5^((n-5)/3) for n≡2. In particular n <= 1+3 log_5(m). Also, the entire nontrivial core has at most 3 log_3(m) vertices: h_min(n) >= 3^(n/3) in each residue class, so multiply the inequalities componentwise. This provides a finite decision problem for each m, not a proof for all m. The core order bound is sharp at m=3^k, by taking k transitive blocks each a cyclic triangle.

For m=23 the strong order spectrum is exactly {6}, and the ordinary order spectrum is every n>=6. A witness is a transitive chain of five vertices, plus a hub beating the first two and losing to the last three. Its six 3-cycles and five 5-cycles all meet at the hub, so H=1+2(6+5)=23. Busch rules out n>=7 since h_min(7)=25 and h_min increases. The check at n<=5 has maximum 15. The same method gives S(25)=S(29)={6,7} and S(49)={7,8}; the finite certificates below cover both orders in each case. In particular even nearby totals can have different strong sizes.

## The precise arithmetic target

The [Chan–Pak conjecture](https://arxiv.org/abs/2308.10214) excludes 7 and 21. With 49, 63 and 343 attained (see certificates), coverage of every odd m>=23, together with the known small odd values other than 7 and 21, is **equivalent** to these two prime-indexed existence statements:

1. A strong tournament realizes each odd prime p other than 7.
2. A strong tournament realizes 7p for every prime p>=5 other than 7.

Necessity: a witness for a prime has only one nontrivial component. A witness for 7p also must have a single nontrivial component: the only possible two-factor splitting would use unavailable 7. Sufficiency: for v_7(m)=0 use prime factors. For v_7(m)>=2, write the exponent as 2a+3b (49 and 343), then use the other prime factors. For v_7(m)=1, either absorb the 7 using a prime factor p>=5, or m=7*3^k. In the latter case k>=2 is handled by 63 and powers of 3; k=0,1 are the two exclusions. In particular, a least counterexample outside the excluded values must be prime or of the form 7p with p prime >=5. An eventual proof for these two prime families and a finite base interval would settle the conjecture; gluing independent components cannot supply those witnesses.

## Why the simplest ring model cannot cover a tail

Suppose a strongly connected tournament becomes transitive after deleting a vertex v. Represent the remaining L vertices in transitive order by bits x_i, with x_i=1 for v→i and x_i=0 for i→v. Strong connectivity holds exactly when x_1=1, x_L=0: the opposite endpoint choices give a source or sink, and the stated choices give a spanning directed cycle through v. All cycles use v. For endpoints i<j with bits 1,0, an odd cycle chooses an even number of interior vertices, in their unique increasing order. Therefore

    H(x) = 1 + sum_{i<j} x_i(1-x_j) [2^(j-i-1) + 1_{j=i+1}].

This exact formula treats the adjacent triangle correctly. Let a=sum_i x_i 2^(1-i) and b=sum_j (1-x_j)2^(j-L), both in [1,2]. Then

    H(x) = 2^(L-2) a b + O(L),

uniformly: the product inserts the backwards pairs of total weight <=L/2, while adjacent triangle corrections are also O(L). In a uniform word with the two endpoints fixed, a and b tend jointly to independent uniforms on [1,2]. For any fixed precision their leading bits are read from disjoint ends as L grows. Since the level set ab=2 has area zero, the fraction of these words with H<=2^(L-1) tends to 2 log 2-1, the area under b=2/a inside [1,2]^2.

Let X=2^(L-1). Longer words cannot contribute: the first-last pair alone has weight at least X, and the empty collection adds 1. There are 2^(L-2)-1 words of lengths 2 through L-1, and at most (2 log 2-1+o(1))*2^(L-2) eligible words of length L. Reversal followed by bit complementation preserves H. It has no fixed words of odd length and at most 2^(j/2-1) fixed words at even length j. Dividing the word total into orbits, the number of distinct odd values <=X realized by a single strong hub is at most

    (log 2 + o(1))*X/2.

There is an infinite dyadic sequence on which at least 30.68% of odd targets are missed by this whole family, even allowing every possible order. This does not prove a missing prime, or rule out multiple hubs or general tournaments. It does rule out proving all strong counts by just one common-vertex cycle model.

## A next test: excess across two overlapping cores

Busch's Lemma 1 gives a useful decomposition for any strong tournament on at least five vertices that is not nearly transitive: two strong induced subtournaments A,B meeting at just v and covering T. Define d_A=H(A)-H(A-v) and similarly d_B. The total weight of packings made only of cycles internal to A or internal to B is exactly H(A)H(B)-d_A d_B: remove precisely configurations that try to use v on both sides. If C_cross counts the weight of configurations containing at least one directed odd cycle not internal to either piece, then

    H(T) = H(A)H(B) + E,       E = C_cross - d_A d_B >= 0.

The inequality is Busch's independent shuffle injection on Hamiltonian paths, not a termwise pairing of cycles. This isolates the quantity that must be controlled to hit prime and 7p totals. In particular every strong 7p witness must cross this decomposition: a nearly transitive tournament has H=2^(n-2)+1, never a multiple of 7 because 2 has order 3 modulo 7. Nearly transitive prime values can only be Fermat primes (if the exponent has an odd divisor >1, the sum of powers factors). In the overlapping case E is even, and for a 7p witness it is strictly positive and congruent to -H(A)H(B) modulo 7: neither factor can equal 7, so equality with the product is impossible. In fact E counts Hamiltonian paths whose restrictions to A or B are invalid plus excess shuffles over pairs of valid restricted paths, after reserving one shuffle for each pair. This gives two exact ways to study the correction. Bare connectivity of the orientation cube does not guarantee steps of size 2, and just knowing that C_cross is large is not enough.

A parallel exact route is a one-vertex extension of an arbitrary base T. For i≠j let W_ij sum H(T − V(P)) over all simple directed i-to-j paths P in T with an even number of vertices. If the added vertex beats a set S, then

    H(T+v) = H(T) + 2 sum_{i in S, j outside S} W_ij.

Each packing either avoids v or has one odd cycle through it, which splits uniquely into such a path and a packing of the complement. The weighted-cut image, not independence of the orientations, is the appropriate discrete intermediate-value target. The transitive-base specialization is the one-hub model above. See [earlier cube windows](chanpak_cube_ternary_windows_20261209.md) for a distinct, rooted construction with exact sparse triples of consecutive odd counts.

## Finite certificate

Each list below is a row-mask adjacency matrix, with bit j of row i indicating arc i→j, indices starting at zero. The lengths of the rows distinguish different orders for the same target.

| H | Row masks |
|---:|---|
| 23 | 14,60,56,48,33,1 |
| 25 | 12,53,56,50,33,1 |
| 25 | 34,16,51,55,97,2,47 |
| 29 | 12,45,56,48,35,1 |
| 29 | 122,84,113,118,96,2,32 |
| 49 | 34,16,19,55,97,6,47 |
| 49 | 252,209,250,242,192,146,32,64 |
| 63 | 246,8,122,81,98,10,34,126 |
| 343 | 158,76,192,36,206,151,41,74 |

To replay, set D[{j},j]=1 and D[S,j]=sum of D[S−{j},i] over i in S−{j} with arc i→j. Sum D[V,j] over all j. For maxima through order six, iterate each of the 2^(n choose 2) upper-triangle orientation masks and apply the same recurrence; maxima at 3,4,5,6 are 3,5,15,45. Strong connectivity of each listed witness is checked by forward and backward reachability from 0.
