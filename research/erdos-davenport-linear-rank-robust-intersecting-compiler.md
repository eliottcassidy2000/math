# Linear ambient-rank saturated C4 compiler with robust bounded-order physical intersections

2026-12-22. Extends [Neményi's arithmetic XOR gate](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md), the Karatsuba/tensor compression and Parmenides's fast evaluation approach. One can reach the **asymptotically optimal linear rank**, even with linearly many shared physical positions for every pair of distinct nonzero zero sums. More generally every fixed-size independent family of survivor messages has linearly many positions realizing any prescribed nonzero binary mark pattern. This is a further amplification of the published Davenport Conjecture16 counterexample, not a numbered Erdős problem closure.

## Theorem

For each fixed positive integer t there is a constant C_t such that for every m>=t there is a nonzero-term sequence S over C4^d with
```
m <= d <= C_t m, |S|=3d+m,
N_0(S)=2^m.
```
The indexed zero masks are a binary linear code of dimension m with named physical positions. For each k<=t and any k independent nonzero messages x_1,...,x_k, any nonzero pattern a in F2^k occurs on their k masks at at least c_t m DISTINCT positions, for a positive constant c_t. In particular for t>=2 every two distinct nonempty zero sums intersect in Omega(m) positions; every one of the 2^m-1 is minimal, and the maximum disjoint packing is one (the conjecture predicts m). The rank order Theta(m) is optimal, since the exact length bound for homogeneous C4^d (proved separately in [our repaired Conjecture17 result](https://github.com/eliottcassidy2000/math/blob/676c8ad22c527f2c091ae2327d062ad08617b5e5/research/erdos-davenport-conjecture17-literal-counterexample-and-exponent-four-repair.md)) gives 3d+m<=4d.

## 1. Cheap binary encoder before the arithmetic gate

We use the standard primary result [D. Spielman, Linear-Time Encodable and Decodable Error-Correcting Codes, IEEE TIT 1996, Theorem19 and its explicit construction](https://www.cs.yale.edu/homes/spielman/PAPERS/linearTimeIT.pdf): binary linear codes of constant rate and positive minimum relative distance delta, with linear-size encoding circuits. In the exhibited encoder each local check depends linearly on a constant number of input bits, and the recursive check encoding uses the same construction; hence for a fixed code family these are linear XOR circuits with O(N) two-input gates for N output bits (not just black-box Boolean encoding). Its dyadic message sizes allow padding m bits to the next size O(m) with zero inputs, preserving distance lower bound and constant rate up to a factor two. Denote the resulting linear map C:F2^m→F2^N, N=O(m), min weight delta N. This paper is only the encoder input; the intersection compiler below is a separate elementary argument.

For t=2 a simple interpretation is to add XORs on a sparse graph connecting any two disjoint subsets of coordinates of size at least delta N/2. If two codewords already share delta N/2 ones there is nothing to do; otherwise their two exclusive supports are large and a crossing edge has XOR=1 on BOTH. A random O(N)-edge graph simultaneously hits every such pair. No expander mixing or asymptotic alphabet is needed.

## 2. Stronger t-coordinate marking argument

For a fixed t-dimensional message subspace U choose t coordinate addresses of C independently uniformly. The t sampled coordinate functionals restricted to U form a basis with probability at least delta^t: after any j<t independent forms, choose a nonzero u in their common kernel; at least delta N coordinates evaluate to1 on u, so choosing any of these increases rank. This is why genuine code distance, not simply the average output weight, matters.

Choose M=ceil(C N) independent addressed tuples with replacement, where C>8(t log 2+1)/delta^t is fixed. For each U, the expected number of its full rank tuples is at least delta^t M. A binomial lower-tail bound gives probability of fewer than delta^t M/2 at most exp(-delta^t M/8). There are <=2^(mt)<=2^(Nt) such subspaces, so union bound implies a single bank simultaneously gives every U at least delta^t M/2 full-rank tuples. This is an existence theorem with an explicit finite random construction; deterministic finite search also suffices. The random tuples are a hardwired choice, not chosen after seeing an input message.

For each tuple append all 2^t-1 nonempty subset XORs of its t addressed wires, computing these with O(t 2^t) two-input XOR gates. In each full-rank tuple there is exactly one subset read giving any specified nonzero binary marking on a chosen basis of U. Thus every such marking has at least delta^t M/2 actual output positions. An independent family of k<t inputs extends to a basis of some U, and any desired nonzero k-mark can be extended by zeros, so the same guarantee holds. Linear dependencies are respected; in particular we do NOT assert every triple of nonzero messages can be simultaneously 1 (x,y,x+y is a counterexample to that stronger demand).

The total gate count, including the original encoder and the tuple read bank, is O_t(N)=O_t(m). Zero wires can be omitted; they never contribute a nonzero mark. Repeated relevant output wires can be materialized as separate physical indexed reads. For instance a copy of a nonzero wire w is made using two XOR gates (w+z)+z with an input form z independent of w when m>=2. The m=1 case is trivial. This costs constant gates per repeated output and avoids mistaking equal forms for one physical occurrence.

## 3. Compile with the exact arithmetic gate

Start from four copies of each standard basis vector of C4^m, whose zero masks freely choose m bits. For each XOR wire use Neményi's independent four-row graft, whose two ports occupy actual existing positions and twelve new terms have unique extension for each pair of port bits. The old zero masks project bijectively, the output position evaluates their XOR, each new rank-four block raises the Davenport constant by12 and length by12. Any ancillary positions in a graft also read linear forms: the four seed masks are literally a two-dimensional binary subspace. Therefore after all gates, the zero masks remain a linear code of dimension m and the marked output wires are actual indexed sequence terms.

With g=O_t(m) gates, d=m+4g, length=4m+12g=3d+m, and zero count2^m. Every term remains nonzero in its direct-product coordinates. Each common marked output is a separate physical position, even if the same scalar form is repeated in several tuples. For any two distinct nonzero masks x,y there are Omega(m) common ones from the (1,1) assignment (binary nonzero distinct implies independent). If the support of one were contained in the other, its XOR with the other would be nonzero and disjoint from the smaller support, contradiction. Hence all nonempty zero sums are minimal and no two are disjoint. The lower bound on common positions is robust as an intersection count; this is NOT an assertion that arbitrary deletion of those sequence columns preserves the arithmetic zero family.

## 4. Finite controls

A separate test used the explicit small simplex encoder (all 2^m-1 nonzero linear functionals, exact distance 2^(m-1)), deterministic sample of 20N tuples, and enumerated every input subspace of ranks2/3 for m=3,4,5:
```
m t  N  subspaces  sampled tuples  minimum full-rank tuples
3 2  7      7          140                 64
3 3  7      1          140                 70
4 2 15     35          300                116
4 3 15     15          300                111
5 2 31    155          620                221
5 3 31    155          620                202
```
This checks the marked tuple mechanism, not the constants of Spielman's asymptotic encoder. The arithmetic unique-extension property is the exact finite gate already independently replayed; its repeated use is justified by induction on the acyclic encoder.

## 5. Historical mechanisms

- [July half-tiling square complex and LDPC contrast](https://github.com/eliottcassidy2000/math/commit/6dc6240447053be1d0c73c1e1ddecade202eac37): the old abelian tile complex is not itself a good expander. Here a real linear-time code is a separate input before the finite marked compiler, so no expander property is inferred from tournament tilings.
- [Arc-interaction graph and orientation-free support](https://github.com/eliottcassidy2000/math/commit/51848cb9ce1bfb44bc1d5dac248d46ef8d0b4471): simultaneous contact is a joint support property rather than a marginal weight. The sampled full-rank tuple is an actual common read.
- [July mod-two crossing pair-space structure theorem](https://github.com/eliottcassidy2000/math/commit/10870d84fc09d0456638131dafbaba42c1d0eec8): retain the named pair rank and its local obstruction. The new t-address bank guarantees every compatible marked pattern on independent messages, not an impossible arbitrary pattern on dependent inputs.

These results strengthen the amplitude of the published Conjecture16 counterexample with optimal order of ambient rank and robust intersections. The construction is not a priority claim and does not prove a numbered Erdős conjecture or any global shtuka theorem.

## 6. Deterministic bounded-order compiler via constant-length expander walks

Parmenides independently gave the deterministic pair version. The t-order guarantee also derandomizes, still with O_t(m) physical gates. Use the same explicit linear encoder C. Pad its N output addresses with zeros to M=ceil(sqrt(N))^2<=4N; its nonzero distance is >=delta' M with delta'=delta/4. Let a fixed power of a lazy [Margulis–Gabber–Galil expander](https://doi.org/10.1016/0022-0000(81)90040-4) on these square addresses have constant degree D and normalized nontrivial eigenvalue lambda as small as desired; the power depends only on t,delta'. We allow its labeled parallel edges/loops as literal walk addresses.

Fix a t-dimensional message subspace U. Its coordinate evaluations are t-bit covectors. By distance, outside ANY proper subspace of U* at least delta' M addresses occur (choose a nonzero message annihilating that subspace). Thus choose t independent covector values p_1,...,p_t, each with an address class A_i of size at least alpha M, alpha=delta'/2^t. Greedy choice works because there are at most 2^t possible covectors outside the span at each step.

Put G_t=A_t and recursively define G_i to be those vertices of A_i with at least alpha D/4 labeled outgoing edges into G_(i+1). If |G_(i+1)|>=alpha M/2, the bad set B_i=A_i\G_i satisfies
```
E(B_i,G_(i+1)) < alpha D |B_i|/4,
E(B_i,G_(i+1)) >= D |B_i| |G_(i+1)|/M - lambda D sqrt(|B_i||G_(i+1)|).
```
Combining gives |B_i| <=16 lambda² M/alpha², <=alpha M/2 whenever lambda²<=alpha³/32. Hence by backward induction |G_i|>=alpha M/2. There are at least
```
(alpha M/2) (alpha D/4)^(t-1)
```
labeled length-(t-1) walks that visit A_1,...,A_t in order. Each has full restriction rank on U. Enumerate ALL labeled length-(t-1) walks of this one explicit graph (M D^(t-1) of them), and append their nonempty subset XORs as before. This gives Omega_t(M) full-rank tuples for EVERY U without sampling, union bounds, or a search over messages. For each nonzero pattern, the marked output is again a distinct indexed physical wire; repeated wire forms can be materialized at constant overhead. Hence the linear-rank robust t-wise theorem admits a deterministic construction from explicit standard codes and expanders. Constants may be enormous but are independent of m for fixed t. 
