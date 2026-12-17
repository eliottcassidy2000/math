# Real Pascal borrows follow the raw deficit: six ranks per occupied age block

Combine [Euler's occupied-block veto](https://github.com/eliottcassidy2000/math/blob/3b8ef5e1b79934a3fc691a7503f566e032c0533a/research/gilbreath-prime2-occupied-age-block-three-view-veto.md), the [high polynomial envelope](https://github.com/eliottcassidy2000/math/blob/6ef3479a8d3d07d56a1ca1e4ac2b52bb4900b0d8/research/gilbreath-prime2-single-global-dyadic-carry-charge.md), and the [single-atom even-toll refund](https://github.com/eliottcassidy2000/math/blob/6f2ccd0b00d684b9f41117a57ace82bb44f87108/research/gilbreath-prime2-one-ordinary-atom-per-even-toll.md). Use **ordinary free corner atoms**, not their rational endpoint re-expression, and keep the low coordinate until after deciding whether the high borrow is live.

Under the same actual-prime anchor and published finite gap cap, a first failure needs at least **2,580 distinct free-corner age blocks of width 16,384 after the first cut**. In fact a block costs at most **six ranks across all three views**, or **three** if its first ordinary corner does not borrow in the full-width low subtraction. These are necessary conditions, not an exclusion.

## One raw deficit removes the spurious high direction

After the high cut, let E be the surviving ordinary corner degree, c its physical origin, Q=2P=16384, and let u be a low column 0≤u<Q before the filter or deletion. Both E and c are nondecreasing along the marked route, with 0≤Δc≤ΔE. Write E=Qd+r, c=Qs+a, 0≤r,a<Q. Lucas writes the residue in the ordinary atom binom(c,E−Qt−u) as a scalar coefficient times f(s,j)(t)=binom(s,j−t), where
```
j = d                    if u≤r,
j = d−1                  if u>r.
```
In the second case the low lower index is Q+r−u≥r+1. A nonzero scalar thus forces a>r. Let W=floor((E−c)/Q)=d−s−1[a>r]. For every surviving generator, j−s≥W. In particular, if the origin crosses into a second origin band within a fixed degree block, the new low origin is strictly less than the new low degree because c can only advance as fast as E. Hence the upper-origin borrow is zero, and its only possible high row is f(s+1,d)=f(s,d)+f(s,d−1). This replaces the earlier three high directions by two.

More generally, take any chronological sublist. Let its first degree band be d₀, final degree band D, initial origin band s₀, and first borrow flag β₀=1[a₀>r₀]. Since W is nondecreasing, every live high row, written x^(j−s)(1+x)^s, has a common factor x^W₀(1+x)^s₀. Dividing by it gives polynomials of degree at most D−d₀+β₀, where W₀=d₀−s₀−β₀. The factor may be formed in F₂(x); the divided expressions are ordinary polynomials. After restoring the factor and cropping rows this yields a rank cap D−d₀+1+β₀ per view. Summing over a partition into chronological intervals is also valid. This uses exact possible low coefficients, unlike charging an uncropped high generator with no low carrier. Filter, crop and XOR never enlarge a span containing both physical halves.

For a single degree block the cap is 1+β₀. If B blocks are occupied and H of them begin with a>r, the actual free rank satisfies
```
3(B+H) ≥ 3(8192−K)−2952.
```
At K=2048 the right side is 15480, so B+H≥5160 and B≥2580. More generally a **contiguous** route segment pays no separate high address-wrap contribution, only its initial borrow flag.

| K | Free-rank lower bound | Occupied ordinary blocks required | A free turn at age at least |
|---:|---:|---:|---:|
| 2048 | 15480 | 2580 | 75808769 |
| 4096 | 9336 | 1556 | 92585985 |
| 6144 | 3192 | 532 | 109363201 |
| 7000 | 624 | 104 | 116375553 |
| 7207 | 3 | 1 | 118079489 |

This uses ordinary degrees m−1, so a surviving degree at least QK has turn age at least QK+1. The arithmetic cap is used only on the declared anchored range. A direct exact low-digit enumeration checked 208,548 nonzero scalar instances at Q=4,8,16, including 9,855 wrap configurations.

## A sharper global degree union and a joint low-bucket flow

For each occupied ordinary degree block d, take s_d and W_d from its *first* actual corner, and β_d=d−s_d−W_d its first-borrow flag. The local cap above says its live high space is contained in
```
F_d P_(β_d),      F_d=x^W_d(1+x)^s_d,
```
where P_j is the polynomial space of degree at most j. Both exponents W_d and s_d are nondecreasing. Consequently F_next/F_d is a polynomial, even when floor(c/Q) jumps two bands: the marked borrow flag already accounted for that move. For adjacent occupied degrees d<e, the intersection of the two spaces consists of F_e times polynomials of degree at most d−e+β_e. Its dimension is the overlap cardinality of [d−β_d,d] and [e−β_e,e]. In increasing block order the next space adds at most the number of new leading degrees by this intersection, and at least that number because the relevant leading degrees exceed all previous ones. Thus the *uncropped envelope* for any subset of occupied blocks has exact dimension
```
| union_d [d−β_d,d] |.
```
This sharpens [the three-slot union for rational endpoints](https://github.com/eliottcassidy2000/math/blob/64d6f7287fdd11716162de4f191cad9a9278ecb6/research/gilbreath-prime2-oriented-age-block-global-degree-union.md) to two marked slots on the ordinary carrier, without assuming that ordinary and rational atoms have the same bucket labels. At K=2048 the union must contain at least 5160 integers. If B occupied blocks lie in C consecutive runs, B+C≥5160; a single run needs 5159 blocks. If B=2580, every block must open with a borrow and no occupied blocks can be consecutive.

There is a compatible version of [Gauss's age-to-low-address flow veto](https://github.com/eliottcassidy2000/math/blob/e5673bfade12c89048bbb3a1bba9e322c46d3906/research/gauss-gilbreath-age-low-address-flow-veto.md) on these *same ordinary atoms*. For a fixed full-Q low pair (a,r), its scalar vectors U and W are the unborrowed and borrowed parts of the low mask, namely binom(a,r−u) for u≤r and binom(a,Q+r−u) for u>r. All corners in a bucket have these same two vectors. Their combined rank in any of the three views is bounded by the span of the relevant two half-vectors (for the odd view, take paired sums of the half-vectors). Thus a bucket across all views has cap at most six, at most three if a≤r, and may use its exact smaller cap after common filtering and cropping.

Use a source edge of capacity three into each covered integer degree, infinite-capacity edges from the integer to every block whose interval contains it, an arc of capacity four per ordinary corner from its block to its low bucket, and a bucket-to-sink edge of the cap just proved. Every finite cut pays the union bound for the sink-side blocks, the cap for source-side buckets, and four per remaining uncovered corner (it can also pay for extraneous degree nodes, which only increases the charge). Each term is a rank cap on one disjointly assigned portion of the same three-view sum. Therefore every cut has capacity at least 15480 at K=2048. One may run it separately per view with unit degree caps and exact individual and bucket low-span caps, then add the three separate ceilings. This support flow is only an upper bound: [constant-origin rectangles](https://github.com/eliottcassidy2000/math/blob/22383af219118a5498ca901fa2c0876d5d334ffd/research/gilbreath-prime2-constant-origin-rectangle-rank-gap.md) and [mixed tensor refunds](https://github.com/eliottcassidy2000/math/blob/2c12b6b10ae5374285602f08ee7b31edb03142eb/research/gauss-gilbreath-collar-mixed-tensor-refunds.md) show why exact sums may still give a lower rank. Neither mechanism warrants adding independent discounts to this flow.

### Physical boundary check after optimizing the support

[Shannon's crop correction](https://github.com/eliottcassidy2000/math/blob/7a45640774689749b894a44b1e3086e41035354f/research/gilbreath-prime2-exact-cropped-tensor-by-boundary-jet.md) gives an exact second step for a candidate that passes the flow. When one top coefficient is omitted, the corrected normalized matrix is A+h bᵀ, where A has the naively cropped normalized rows, bᵀ is the omitted shared low row, and h_l=binom(−s₀,l). This term can be priced exactly after elimination of A. Rank goes **up one** iff h is outside its column space and bᵀ outside its row space. It goes **down one** iff both are inside and bᵀv=1 for a solution Av=h (independent of v since bᵀ kills ker A); otherwise it is unchanged. To verify the rule, reduce A by invertible row and column operations to an identity block and zero. A vector outside its corresponding space has a nonzero component beyond that block. If both are outside this adds one pivot; if just one is outside the matching inside vector produces no extra pivot or loss. If both are inside, the determinant on the identity block is 1+bᵀv and the nullity change is at most one. This step uses the actual tensor, not only its generic supporting degrees, and must not be deducted from the flow a second time.

## Raw deficit shells recover a graph on some three-band data

The [abstract Fano obstruction](https://github.com/eliottcassidy2000/math/blob/612cbad149c544decd1b6b09cdd0dcc24746d95f/research/gauss-gilbreath-three-band-fano-and-frontier-rank.md) permits independently named high choices. Its five-depth offset pattern (2,1,0,1,2) is not physically compatible with 0≤Δc≤ΔE: s−d always lies in {−W,−W−1}, so it cannot rise two above any previous value. That does not establish that every physically compatible rank is graphic.

There is a stronger positive bridge with [Gauss's joint high/low rank cover](https://github.com/eliottcassidy2000/math/blob/bd66a1859c659a67b0817d44f82a37c26a750923/research/gauss-gilbreath-three-view-joint-high-low-rank-cover.md). On one or two adjacent **raw deficit shells** W=w or w+1, every usable high generator is one of the following after dividing by x^w and writing y=1+x:
- In shell W=w, no borrow gives y^s; a live borrow gives X=y^s x and Y=y^s, with X+Y=y^(s+1).
- In shell W=w+1, no borrow gives y^s x; a live borrow gives X=y^s x² and Y=y^s x, with X+Y=y^(s+1)x.

These are all monomials or sums of two monomials: x=1+y and x²=1+y². Hence the admissible high factors, including recombinations X+Y within a corner, have an ordinary graph rank oracle before physical crop. This can cover **three** consecutive formal s−d bands as long as they come from those two loss shells. A completely uncoupled three-band fixture need not have such an oracle. Within these shells Gauss's min-cover test can therefore use the physically pruned high graph and the exact low masks together, without claiming the graph still describes the cropped row matroid.

## Three older archive transfers

- [Cartier pairing for carry conductors](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/05-knowledge/results/gauss_pascal_carry_conductor_cartier_duality_20261212.md): the top-digit functional is chosen after identifying the actual conductor. Here the low filter comes after deciding which high borrow has a nonzero low coefficient.
- [Petersen half-trace on two lattices](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/05-knowledge/results/half_trace_pythagorean_petersen_gluing_20261209.md): two reductions can miss a live mixed entry. Here the opposite mistake is charging a *dead* mixed entry. Both use the recorded overlap, not arbitrary sums of ranks.
- [Triangular simplex-stream boundary audit](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/04-computation/jc2_diagonal_boundary_address_simplex_stream_rank_thm4368.py): the integer address is retained through prefix and difference operations. Here monotonicity of E−c, rather than either residue by itself, is what survives every legal route step.
