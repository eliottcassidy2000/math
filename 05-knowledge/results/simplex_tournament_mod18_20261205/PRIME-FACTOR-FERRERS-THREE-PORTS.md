# Prime-factor Ferrers diagrams and the three-port packing theorem

This extends the [F=U+S divisor classification and tagged repair](../trijection_reset_20261020/arithmetic.md), the [square-divisor-sum Fano bank](../unifying_relations_20261028/THEORY.md), and the [constructive three-port tournament gluing](TERNARY-FANO-LEAST-CYCLE-ADDRESSES.md). The new normal form is for multiplication, not a new proof of unique factorization or a claim that the packets' balance survives arbitrary multiplication.

## 1. A local alphabet from the old balance

Let F count proper nontrivial divisors, U the prime ones, S the squarefree ones. U is contained in S, so the meaningful balance is F−S=U. For p, p³, p²qr with p,q,r distinct in the last case, the balances are 0=0+0, 2=1+1, 10=3+7. In the mixed packet the squarefree part is the seven nonempty subsets of a three-port support {p,q,r}; there are three nonsquarefree proper divisors p²,p²q,p²r. The old bijection ℓ↦p lcm(p,ℓ) uses a tagged copy of the three primes. It does not duplicate the existing divisors p,q,r. For p³, the tagged p maps to p².

Start from N=product p_i^(a_i). Draw a column of height a_i for each labelled prime p_i; its cells are available occurrences of the prime. The three tiles are a single cell, three cells in one column, and two cells in an anchor column plus one in each of two different other columns. The last tile starts with three empty ports of sizes (2,1,1), rather than by deleting seven patterns. Label the available cells, and forbid reusing a cell. This is an exact factorization-string model after commutative shuffling, not contiguous substring matching. N=1 uses the empty diagram.

## 2. Exact gluing theorem for all exponents and all numbers of rows

Ask for d mixed packets. Prescribe for each prime i:
- b_i cubes at that prime;
- c_i mixed rows anchored at that prime;
- s_i occurrences of that prime as a satellite.

Then a packing exists **if and only if**
```
sum c_i = d
sum s_i = 2d
0 <= s_i <= d - c_i
3b_i + 2c_i + s_i <= a_i
```
All variables are nonnegative integers. Leftover cells are singleton packets.

Necessity is immediate: a row cannot reuse its anchor as a satellite or use the same satellite twice. For sufficiency, make one node for each anchored row and one node for each prime label. A row can receive two different satellite labels other than its own anchor. Give each permitted row–label edge capacity one. Supply s_i units at label i and allow two units per row at the sink. By integral max flow, the necessary and sufficient conditions for serving the supplies are that for every subset J of labels, its supply is at most the sum, over rows, of min(2, number of labels in J allowed at that row). This is the min-cut inequality after optimizing whether each row goes on the source or sink side. For |J|=1 this is s_i≤d−c_i. For |J|=2 it is the sum of the two singleton inequalities. For |J|≥3 each row allows at least two labels, so the bound is just 2d. Thus **there is no hidden higher-overlap constraint**. After filling the rows, place the specified cubes and assign actual Ferrers cells in each column.

In particular, for *anchored* c_i and b_i one can omit the s_i variables and test just
```
a_i - 3b_i - 2c_i >= 0 for all i,
sum min(d-c_i, a_i-3b_i-2c_i) >= 2d.
```
With exactly three primes, every mixed row has its satellites forced: s_i=d−c_i. For mixed rows alone, the maximum possible is min(min_i a_i, floor(sum a_i/4)); indeed each residual a_i−d can be assigned to the anchors up to that cap, and the caps sum to at least d.

## 3. A Zeckendorf-like normal form, without a false greedy law

If A=sum a_i, b=sum b_i, the total number of packets is A−2b−3d. To get a reproducible shortest string, maximize 2b+3d subject to section 2. This is a finite exact algorithm: for each d, walk along the prime columns with a DP indexed by cumulative anchors (up to d) and cumulative satellites (up to 2d), maximizing cubes. Ties can be broken lexicographically by the column records (b_i,c_i,s_i), then by filling the earliest remaining satellite port with the least prime that leaves an integral feasible flow. Order equal-anchor rows and take cells bottom-up. This yields a unique *chosen* representative; it does not claim that all minimum packetings agree, or that the raw multiplicative relations are greedy-confluent. With given factorizations the DP is polynomial in the number of occurrence cells, not a method of discovering the primes.

Two opposite greedy routes fail:
- 120=2³·3·5. Taking 8 first leaves 3 and 5: three packets. Taking 60 first leaves 2: two packets.
- 720=2⁴·3²·5. Taking the least mixed packet 60 first leaves 12, which has only singleton tiles: four packets. The optimum is 8·90, since 90 is anchored at 3. Both decompositions can be checked directly from the exponents.
- Even maximizing the *number* of mixed rows can fail: at exponents (1,3,3) the no-mixed choice has two cubes and one single. The maximal mixed count is one, but choosing it leaves no cube and takes four packets total.

On the three-prime slice, the exponent count d+c_i at each prime means that d fills one horizontal layer across all three columns, and the anchor selection places a further d cells in individual columns. Cubes are vertical carries in threes. This is a genuine Ferrers implementation of local selection and global normalization, even though no Fibonacci recurrence is assumed.

## 4. What the Fano and square-divisor-sum links remember

The squarefree Boolean skeleton of p²qr is an eight-state cube. Its seven nonzero masks are the same Fano address system as for the three deleted-port panels, and XOR of masks is square-class multiplication. **But availability is integer arithmetic**: taking square class sends the mixed packet to qr, and sends both p and p³ to p. Replacing exponent counts by their parities erases both the anchor and the difference between a cube and a singleton. One can use Fano incidence for the shadow, and the flow theorem for the legal lift.

The earlier square-sigma circuit 364=2²·7·13 is one mixed tile; σ(364)=7·8·14=28². Product decomposition and sigma decomposition are different. Reusing a prime across disjoint occurrence cells is legal for factoring N but not for multiplying the packets' sigma values. For example 520=8·5·13=4·2·5·13; the latter formal product of sigma weights gives 1764, but the true sigma is 1260. On gluing, first sum the exponents at each prime and only then evaluate 1+p+...+p^a. Indeed 364 multiplied by any nonunit cannot itself remain a single balanced tile, by the original shape classification. The correct invariant of the construction is the exponent inventory, not the local divisor-count equality or a local square certificate.
