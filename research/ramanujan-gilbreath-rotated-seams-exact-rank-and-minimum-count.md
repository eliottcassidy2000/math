# Rotating a binary Gilbreath seam: exact rank and minimum number of cuts

The [chronological tail theorem](https://github.com/eliottcassidy2000/math/blob/527c42a823fc3331795ca6d35b21cc300811d3ce/research/ramanujan-gilbreath-all-history-sharp-chronological-horizon.md) identifies the invisible parity differences of one length-N tail through horizon H: in initial coordinates, they are multiples of D^m, where D=1+x and m=H+P, with P the least power of two ≥max(1,H). Here rotate the initial word cyclically, expose a new seam, and run the same chronological parity experiment independently at each chosen seam. This is a model of registered observations, not a claim about prescribing repeated prime gaps.

Let C be the largest power of two dividing N, so D^C exactly divides 1+x^N. If m≤C, **no combination of rotations improves the one-seam rank**, which is m. In particular at dyadic width no rotated parity experiment adds rank before the original experiment becomes complete. Reflection never adds rank, at any width; D is reciprocal and the set of degree-<N multiples of D^m is reflection invariant.

If m>C set r=m−C. Make cuts at 0=s₁<s₂<…<s_k<N and let s_(k+1)=N. Write n_i=s_(i+1)−s_i, and shorten the i-th block from its right by r positions, deleting it if n_i≤r. Define
```
K = Σ_i (n_i−r)₊,
J = number of distinct residues mod C among the shortened positions.
```
Then the combined kernel has exactly K−J dimensions, so the rank is N−K+J. The *minimum number of seams* for full parity reconstruction is therefore
```
max(1, ceil((N−C)/(m−C)))   when m>C.
```
For example at N=12 and H=3, P=4, m=7, C=4, r=3. Cuts at 0,3,6 already recover all 12 bits, while two cuts can never do so. At width 16 and the same H, all rotations still give only seven independent parity coordinates.

## Polynomial proof

Write b(x) for an initial difference, with deg b<N. If b^(s) is the word rotated to start at s, then
```
x^s b^(s) = b + (1+x^N) b_<s    over F₂,
```
where b_<s keeps the original positions below s. Multiplication by x is a unit modulo D. When m≤C this identity proves every rotation leaves the one-seam kernel unchanged. When m>C, requiring D^m|b and D^m|b^(s) is equivalent to D^m|b and D^r|b_<s. Taking successive differences says that every between-cut segment, using its own offset, is D^r v_i; the last one follows by subtracting the others from b. The remaining global condition is
```
Σ_i x^(s_i) v_i = 0  mod D^C = mod (1+x^C).
```
There are K free coefficients, indexed by precisely the shortened positions. Each coefficient enters the equation as a standard basis vector at its residue modulo C. This gives rank J on the coefficients and kernel K−J. It also gives a literal decoder for differences: cyclic rotation matters only through overlapping residues of the shortened blocks.

For k cuts, K≥N−kr. If k<(N−C)/r then K>C≥J, so reconstruction is impossible. To attain the asserted minimum, if kr≤N use k−1 blocks of length r and one last block of length N−(k−1)r. Only the last block survives shortening; its length is N−kr≤C, so its residues are distinct. If kr>N divide into k positive blocks of length at most r; then K=0. This proves sharpness including adaptive seam selection for parity-only reconstruction against a zero transcript: fewer cuts leave a nonzero difference that gives the exact same answers along that branch.

## Audit and scope

Literal bit-matrix elimination tested 22,526 triples of width 2–11, horizon and cut set. Rotating a tail puts the old linear boundary in a new place, but in dyadic width all boundaries alias modulo the same Pascal power. In nondyadic width the seam defect contributes genuinely new data, like the marked boundary that is preserved rather than forgotten in a [shortened Pascal output code](https://github.com/eliottcassidy2000/math/blob/d9e2d1ebf33a512a482770eb4e3d6d8a5a2b0e3/research/ramanujan-gilbreath-output-erasure-pascal-footprint.md). These ranks concern lane **parities** inferred from exact binary-control weight maps, not the possible extra information in integer counts, and do not guarantee access to controlled seams on consecutive primes.
