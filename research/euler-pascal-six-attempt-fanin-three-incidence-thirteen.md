# Six attempts cost thirteen incidences in the six-site fan-in-three model

Use the original lower-triangular Pascal clock, the marked 12-bit tape with toggle mask 2062, and its 299 low-toggle bad alternatives. Restrict support to the six physical coordinates {1,2,3,4,5,12}, allow pools of at most three, one silently wrong reply, and forbid rereads. The [six-query construction](https://github.com/eliottcassidy2000/math/blob/3669741ab7221ba6087fe83f76062b271e97d58e/research/hadamard-gilbreath-pascal-six-distinct-global-fanin-three.md) attains the minimum attempt count. At that attempt count the **sharp worst-case incidence cost is 13**. Thus within this six-site inventory the extra saved attempt raises the bill by comparison with the [seven-attempt pairwise strategy of cost 12 on the full inventory](https://github.com/eliottcassidy2000/math/blob/ab172c1eb98b218f367bb31a0f550f95755054fd/research/euler-pascal-seven-attempt-pairwise-incidence-twelve.md). These optimize different query inventories; no universal claim about incidence at six attempts and twelve available sites is made.

The complete cost-13 tree follows. Masks are decimal with bit 0 at input 1. Internal nodes are [probe, reference-match child, mismatch child]; the leaf verdict is acceptance iff the path has used at most one mismatch.
```js
const tree=[3,[5,[2056,[14,[2048,[],[2065,[],[]]],[8,[2054,[],[]],[]]],[10,[2048,[2060,[],[]],[]],[]]],[4,[8,[2051,[2060,[],[]],[]],[]],[]]],[2,[5,[8,[2053,[2058,[],[]],[]],[]],[]],[]]];
```

Use the [seven-attempt pairwise replay](https://github.com/eliottcassidy2000/math/blob/ab172c1eb98b218f367bb31a0f550f95755054fd/research/euler-pascal-seven-attempt-pairwise-incidence-twelve.md) with these precise changes:
1. Generate all masks m with `pop(m)<=3 && (m&~2079)===0` instead of singleton/pair masks; there are 41 legal nonzero masks. The incidence cost is pop(m).
2. Run the weighted minimax recurrence at b=6 and w=12 or 13. It returns false at 12 and true at 13. In each child subtract the full queried incidence count, with no distinction for erroneous answers. Track selected masks physically via U. Stop only when the reference or all bad tapes have been eliminated.
3. For an independent upper check, enumerate d*=2062 and all d of weight at most three, using the answer displacement dot product against Pascal(d) XOR Pascal(d*). Follow the tree with no error and with the one possible error at each of its six positions. Confirm verdict, no repeated query, and total weight at most 13.

The computation keeps the actual Fourier pairing against raw input coordinates; it does not transpose the Pascal transform. This is a finite parity witness, not an arithmetic renewal result.
