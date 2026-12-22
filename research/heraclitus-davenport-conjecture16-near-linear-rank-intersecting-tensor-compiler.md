# Near-linear-rank maximal counterexamples to the 2011 zero-sum Conjecture 16

2026-12-22. Builds on Hardy's original verified counterexample, [Neményi's exact zero-sum XOR graft](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md) and Hardy's subsequent ternary/Karatsuba recursive observation. Their complete-graph construction takes Θ(m²) group rank; the ternary recursion reduces this to Θ(m^log₂3). The new theorem improves the exponent to 1+o(1). This amplifies the already verified refutation, not a new priority claim.

## Theorem

For every m≥2, there is an equality sequence in C4^d such that
```
d ≤ m exp(O(sqrt(log m))),
|S|=3d+m, N0(S)=2^m,
all 2^m−1 nonempty zero-sum subsets are minimal and pairwise intersect,
maximum disjoint packing = 1.
```
Thus the maximal failure of the [published Conjecture 16](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/) needs only near-linear rank in its equality exponent, instead of quadratic rank. For every ε>0 one can instead choose a fixed finite tensor kernel and get O_ε(m^(1+ε)). The proof is existence; a deterministic construction can enumerate the good finite kernels, without any efficiency claim for that search.

## 1. Intersecting systematic binary codes of constant rate

Call a binary linear code intersecting if the supports of any two nonzero codewords meet (including the same word). For dimension k, include the k systematic coordinate reads and choose 5k independent uniformly random linear functionals. For distinct nonzero messages u,v, which over F2 are linearly independent, the chance a random read takes value one at both is 1/4. The chance all 5k miss is (3/4)^(5k). There are fewer than 4^k ordered pairs, so the probability of any bad pair is at most
```
(4(3/4)^5)^k=(243/256)^k<1.
```
Identical nonzero inputs already share a systematic nonzero coordinate. Thus a good systematic code of length 6k exists for every k, with no asymptotic coding theorem required. If some additional read is zero or repeated it can simply reuse that value. A literal circuit computes all 5k extra linear reads with ≤(k−1) XORs each, retaining its intermediate reads. That last retention is useful in the arithmetic compiler; it cannot destroy any original intersections.

## 2. Tensor products preserve the intersecting property

Let C1,C2 be systematic intersecting binary codes of dimensions k1,k2, and view a tensor message as a k1×k2 matrix. First encode every column by C1; then encode every resulting row by C2. Two nonzero message matrices each have a nonzero column. Apply C1's intersecting property to those two columns (they need not have the same column index). There is a common encoded row at which both whole intermediate rows are nonzero. Applying C2 in that row supplies a common 1 in the final tensor arrays. Thus the tensor product is intersecting on its **entire matrix message space**, not merely on decomposable tensors. Systematicity and injectivity also survive.

Equivalently for each nonzero pair of tensor messages, at least one pure tensor of the two selected banks has nonzero dot product with both. Hardy's ternary three-read bank is the special case k=2, length3; the constant-rate higher-dimensional kernels give the improved exponent.

## 3. Circuit count with mixed tensor sizes

Let M=2^ell be the least power of two ≥m, and put h=ceil(sqrt(ell)). Divide the ell binary exponent bits into j=ceil(ell/h) groups of at most h bits. Set their tensor dimensions k_i=2^(group size), product M. Use the systematic 6k_i codes from part 1. Final code length is at most 6^j M. At axis i, increasing each systematic block of length k_i to length 6k_i costs at most k_i−1 XORs per added output, regardless of extra unused intermediate wires. If A_i is the array length after axis i, the number of gates is bounded by
```
Σ_i (k_i−1)(A_i−A_(i−1)) ≤ 2^h · 6^j M.
```
Since h,j=O(sqrt(ell)), this is M exp(O(sqrt(log M))). Restrict the initial M inputs to the first m and set the rest to zero; zero wires can be pruned, equal-input XORs replaced by zero, and XOR with zero replaced by its other input. The restricted code remains injective and intersecting, while the gate count cannot rise.

Alternatively use a fixed base dimension k sufficiently large with log_k(6k)<1+ε, pad to its next integer power, and tensor copies of that base kernel. The constant k in the gate count and padding depends on ε, giving the stated O_ε bound. This uses actual gate counts, not merely a rank bound on the final codeword set.

## 4. Transfer into the actual saturated modular sequence

For self-containment, the previously verified seed is
```
1000,0100,0010,0110,1330,1330,0001,0001,3123,3123,1011,1011,2111,2111
```
with four zero masks 0,3854,12494,16320 (binary indexing). Their inclusion bits at positions 9 and 7 are exactly the four input pairs, and position 2 is their XOR. Hence replacing those two seed columns by charges on two existing physically named input positions, in four new independent coordinates, and appending the other twelve columns, forces unique extension of every old zero mask. Each physical output bit of a seed is an F2-linear combination of its input bits, so the full zero-mask code remains linear.

Start with m separate basis blocks of four copies each in C4^m. Their 2^m zero masks are precisely independent original bits. Graft this seed at every two-input XOR gate of the pruned tensor circuit. An input reused at multiple gates receives charges in different independent new coordinates; previous constraints remain unchanged. For G gates, d=m+4G and |S|=4m+12G=3d+m. All terms remain nonzero. The exact number of zero masks stays 2^m and D(C4^d)=3d+1, so the equality hypothesis is literally attained. Every cyclic order-two quotient lowers the Davenport constant by two as proved in [the independent Conjecture 16 receipt](https://github.com/eliottcassidy2000/proven-conjectures/blob/8a7328214dbbfe2175bd20021774ffdd75e4fc7d/disproved/chang-chen-qu-wang-zhang-2011-conjecture16.md).

Every final code output occurs at a physical position, and the code is intersecting. Hence any two nonempty arithmetic zero masks intersect. If a nonempty mask x were properly contained in another y, their binary XOR would be a nonempty zero mask disjoint from x, contradiction. All 2^m−1 nonempty masks are therefore minimal and the maximum disjoint packing is exactly one. The proof does not discard auxiliary positions; they are additional intersection tests, not additional free bits.

## Archive transfers

- [Masked multiplication tensor minimal-rank biclique slices](https://github.com/eliottcassidy2000/math/commit/ec48bbeceeaf3cf5ae8b3e47e62c24ee9b56fb98): two ordered input factors and their actual shared output marks must be retained. Our tensor proof works on all matrices, not just pure outer products.
- [Recursive tournament tiling tetrahedral XOR atoms](https://github.com/eliottcassidy2000/math/commit/5fc017ea237f7839faa6563bda7df0e511f5d878): the named XOR relation is different from a neutral unlabeled isomorphism class. Here each XOR is physically enforced by a saturated modular graft.
- [July independently matching disjoint tensor grids for the eighth resultant jet](https://github.com/eliottcassidy2000/math/commit/310a26d1be7e3458bfe19f40b770161664b0baef): product-coordinate evaluations retain multiplicative structure only with their actual marks. Here the tensor bank must handle arbitrary internal matrix messages, not assume the intersections of pure factors give a proof automatically.

This is a proved asymptotic compression of the already verified counterexample family, not a claim that the near-linear bound is optimal or that a numbered Erdős conjecture is solved.
