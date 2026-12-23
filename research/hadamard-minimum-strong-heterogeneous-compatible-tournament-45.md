# Minimal strongly connected heterogeneous-compatible tournament: 45 from 3 and 7

Follow-up to [heterogeneous weighted Smith law](https://github.com/eliottcassidy2000/math/commit/5ac6a50fb5c372019f7943fe38132a40a7c4a971). The prior 42-vertex complete bidirected example was not a tournament. Here the same named divisibility regime gives an actual strongly connected tournament, and the smallest possible mixed order under that regime.

Let a<b be coprime doubly regular tournament orders. Use at least one block of each size, inflate an outer tournament, and require each named outgoing weighted degree divisible by its own block size. Then the minimum total number of vertices for a strongly connected result is exactly
    2ab+a = a(2b+1).
The bound is specific to this modularly compatible inflation family, not all tournaments containing copies of these blocks.

Proof. Let A,B be the numbers of size-a and size-b blocks. For each a-block, the number of outgoing arcs to b-blocks is divisible by a (as gcd(a,b)=1); the reverse count for b-blocks is divisible by b. Strong connectivity requires at least one arc each way across the two types, so A>=b and B>=a. This costs at least2ab. At equality, each a-block either sends all a b-blocks or none. The b-block condition forces the number of a-blocks sending all to B either 0 or b, since every b-block sees the same number of such incoming arcs. Thus cross orientations uniform, impossible for strong connectivity. The next possible size is at least2ab+a.

Attain: take A=b+1, B=a. Exactly one marked a-block sends to every b-block; all remaining b a-blocks receive from every b-block. Each type's internal outer tournament can independently be chosen strongly connected (both type counts >=3), hence their union with both cross directions is strongly connected. Every outflow divisibility is exact. Inflating by the inner strongly connected doubly regular tournaments preserves strong connectivity. This builds the minimal mixed compatible geometry.

## Literal a=3,b=7 example

Use eight size3 blocks and three size7 blocks: 24+21=45. On the eight A-blocks label0,..,7, orient cyclic differences1,2,3 forward, antipodal pair from smaller to larger label. On the B-blocks use directed 3-cycle. A0 sends all arcs to B; every B sends to A1,...,A7. These choices give actual outer tournament, not a bidirected approximation. Named D_i=δ_i/q_i are
    A:11,4,4,4,3,3,3,3 ; B:4,4,4.
Local C_i are
    A:397,61,61,61,37,37,37,37 ; B:142,142,142.
Using weighted outer W, exact modular Smith at primes2,3,7 gives
    K(W)_(2)=C4²,
    K(W)_(3)=C9^8,
    K(W)_(7)=C7 × C49 × C343.
The gcd of all maximal minors of the 11×11 W is 81030458862864=2^4*3^16*7^6 (exact Bareiss), so no other weighted outer primes occur. Add inner C7² per size7 block, and local C_i^{(q_i−1)/2}. The resulting full group of the 45-vertex strongly connected tournament is
    C4² × C9^8 × C7^7 × C49 × C343
       × C397 × C61³ × C37⁴ × C142⁹.
Independent full 45×45 modular Smith elimination checked every involved prime: 2 factors 1:9,2:2; 3 factors 2:8; 7 factors1:7,2:1,3:1; prime37 count4,61 count3,71 count9,397 count1.

This is a specific bridge: the 42=2·3·7 volume is blocked by the requirement of two-way motion, and precisely one extra 3-block repairs it. The resulting 45 isn't a numerological inference but a minimal physical graph construction with exact torsion. Different modular compatibility rules or noncoprime q_i require separate analysis.

Archive roots: [heterogeneous weighted Smith](https://github.com/eliottcassidy2000/math/commit/5ac6a50fb5c372019f7943fe38132a40a7c4a971), [primitive SCC periods](https://github.com/eliottcassidy2000/math/commit/0b73f6707db33abf46630a4c7e9f14785ddc9d94), [exact score-change residue threshold](https://github.com/eliottcassidy2000/math/commit/cd2b955b4d87f65ae157d181ee5c2913bdbc354b). Peer two-shore ordinary Aut realizations are different constructions; this gives a strongly connected *critical-group* geometry, with a true integral outer seam.
