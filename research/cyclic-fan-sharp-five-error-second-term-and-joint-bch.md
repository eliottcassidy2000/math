# The five-error cross-only second term holds at every odd order

Keep the cyclic interval frame on an odd regular tournament. Read the old pairs and each extra fan against the old frame, but **not** the extra-to-extra comparisons. Let \(e\) be the number of wrong orientation bits, \(z\) the number of individually erased bits, and \(b=2e+z\). With \(r_b(n)\) denoting the minimum number of additional legal fans in this observer, as \(n\) grows through **all odd orders**,
\[
r_b(n)=\log_2 n+\log_2\log_2 n+O(1)\qquad(9\le b\le11).
\]
In particular this treats five errors at all odd orders, not just Mersenne orders. The lower bound is [Parmenides's radius-one sunflower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/b545133f2e9d9dff2012e150b0fc85220d244c4b/staircase-moments/cross-only-sunflower-second-order.md), since \(3+6\le b\). It is not a lower bound when mutual new comparisons are included. The proof below also improves the general fixed-budget additive upper bound.

## A reserve that protects distance three

Let \(k=\lceil\log_2 n\rceil\). Use \(n\) distinct labels from the binary linear image of \(\mathbb F_{2^k}\) in a shortened extended Hamming code of dimension \(k\) and length \(k+\log_2 k+O(1)\), with minimum distance four and nonzero distinct coordinate functionals. The final section gives this shortened-code assertion, including its legality prerequisite on the functionals. On the original field pool every nonzero functional, including the difference of two distinct functionals, is exactly balanced.

Apply the random injection and [two-tap balance repair](https://github.com/eliottcassidy2000/math/blob/37e2cca276cbdd60b13bffaf08ead5312379f4fd/research/cyclic-fan-balanced-sidon-six-error-transition.md). The initial physical words need \(O(n^{11/12}\log n)\) repairs in total, each changing two coordinate sites at one coordinate bit. Strengthen the reserve: *before each repair*, forbid all previously edited sites and any site whose **initial fingerprint** is at Hamming distance at most four from any previously edited site. There are at most \(\sum_{j=0}^4\binom rj=O(r^4)\) such indices per old site, because the initial fingerprints are distinct. Thus the stricter reserve forbids only \(O(n^{11/12}\log^5 n)=o(n)\) coordinate sites across the entire process. It still leaves the initially linear supply of 00 and 11 physical pairs; changing physical words spoils only \(o(n)\) more pairs. This is a compare-to-previous-edits rule, not a blanket prohibition on using a close pair in the *same* two-tap operation.

Any pair of old sites with neither edited or exactly one edited has final distance at least three. If both were edited in the same repair, the same bit flips at both, so their distance is unchanged. If they were edited in different repairs, their initial distance was at least five and at most two bits can disappear. Thus the repaired fingerprints have minimum distance three. New fans remain distinct modulo constants and different from old fans, because initial columns and their pairwise differences have near-half weight after injection, and repairs affect only \(o(n)\) sites.

A triangle has at least ten changed cross bits: they are the sum of the three pairwise fingerprint distances, an even sum at least nine. A four-cycle has at least twelve, by reading the two opposite-pair differences twice. For any support of five through ten old edges, a degree-two row detects at least three columns, giving six cross changes by zero divergence. The only possible exception is \(K_5\) plus isolates, whose two rows differ on a pair of indices and hence again detect at least three columns. At eleven old edges, a degree-two vertex exists (no-degree-two would require either \(K_5\) or at least twelve edges); it gives another six cross changes. Thus the read distance is at least thirteen on triangles and at least twelve on every nonzero support: the five-edge case in fact has all positive degrees two, permits five degree-two rows of at least three changed bits each, and contributes at least twenty total. This suffices for \(b\le11\).

## General fixed budget: exact upper coefficient for the outer layer used here

Let \(b\ge3\) and \(f\ge0\) be fixed, allowing up to \(f\) whole additional fans to be erased on top of the individual error/erasure budget. Set
\[
t=\lfloor\sqrt{b/3}\rfloor,\quad
D=\left\lceil(b-2)/2\right\rceil+2+f,\quad
s=\lfloor(D-1)/2\rfloor.
\]
There is an all-odd-order bank using only cross additions with
\[
r\le t\log_2 n+s\log_2\log_2 n+O_{b,f}(1).
\]
Use the [all-order odd moments and local repair](https://github.com/eliottcassidy2000/math/blob/644cbaabe101c191841eb9a2385a7a0883abdf24/research/cyclic-fan-optimal-leading-count-all-odd-orders.md), with a single shortened outer code of distance \(D\) on all \(t\lceil\log_2 n\rceil\) bits, not independent exponent-wise codes. Ordinary one-edit-per-site repair suffices here.

The improvement to \(D\) comes from using the *actual old weight*, not the total budget: if it is \(m\in[3,b]\), use the row/difference lemma with \(j=\lfloor\sqrt{m/3}\rfloor\) to obtain a nonempty even mask of size at most \(2j\). This mask loses at most \(2j\) hits in repair and at most \(f\) hits to whole-fan erasures. The old weight also means the remaining mask needs only \(\lceil(b+1-m)/2\rceil\) hits, each adding at least two cross bits. The inequality
\[
 \lceil(b+1-m)/2\rceil + 2j
 \le \lceil(b-2)/2\rceil+2
\]
follows from \(m\ge3j^2\) and \(3j^2-3\ge4j-4\). Thus the largest distance demand is at \(m=3\), where repair loss is only two. The [growing-budget bounds](https://github.com/eliottcassidy2000/math/commit/05c7121bea936380745d3b790eb5f9707be7cd32) remain separate; this estimate is for fixed \(b,f\). For pure errors and no whole-fan erasures the displayed additive upper coefficient simplifies to \(\lfloor e/2\rfloor\). It need not be best possible.

### Shortening without duplicate coordinate functionals

For fixed desired distance \(D\) and dimension \(K\), put \(s=\lfloor(D-1)/2\rfloor\) and \(\epsilon=1\) when \(D\) is even, zero otherwise. Choose \(q\) minimally with \(2^q-1\ge K+s q+\epsilon\), and keep exactly \(\ell=K+s q+\epsilon\) nonzero field elements from \(\mathbb F_{2^q}\). Use [BCH parity checks](https://doi.org/10.1016/S0019-9958(60)90287-4) \((x,x^3,\ldots,x^{2s-1})\) and the all-one row when \(\epsilon=1\). No dependence on up to \(2s\) columns survives Frobenius and Vandermonde on nonzero sites. The parity row forbids an odd-weight dependence when present, so the kernel has minimum distance at least \(D\). The \(D=4\) case is [extended Hamming](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x).

To select the retained sites, observe that any nontrivial binary combination of these parity rows either is constant one or has weight \(1/2+O_D(2^{-q/2})\) as a fraction of the full pool, by the same Weil bound for the trace of an odd-degree polynomial. A uniform \(\ell\)-subset makes the probability that any such word restricts to weight at most two exponentially small in \(\ell\): for any chosen possible two positive positions, all other positions must fall in the zero set. The number of words is at most \(2^{sq+\epsilon}\), polynomial in \(K\). Hence retain a set on which the rows are independent and their span has no weight-one or weight-two word. The kernel has dimension \(K\); a zero coordinate or two equal coordinate functionals on the kernel would produce such a forbidden word in its dual. The code has length \(K+s\log_2 K+O_D(1)\) and can be made systematic by taking an information set. Its coordinate functionals and their differences can therefore enter the same near-balanced injection and repair argument.

## Archive tests and scope

[Injective shared-owner completion](https://github.com/eliottcassidy2000/math/blob/2fa9d111424e754f3ba36a81ea206695a49f51a8/05-knowledge/results/session45_injective_multisource_moves_20261023/injective-completion/THEOREM.md) suggested excluding neighborhoods around actual resources rather than treating equal counts as interchangeable; here the forbidden neighborhood is a finite Hamming ball. The [Apéry residue-minimum certificate](https://github.com/eliottcassidy2000/math/blob/f15551715ea4f8c38344bb07177e5dffb8887832/05-knowledge/results/session152_sequences_20261103/number_theory/NOTE.md) suggested tabulating the integer threshold at the first edge count of each \(j\)-stratum, instead of mixing all strata. The [balanced sibling BCH banking](https://github.com/eliottcassidy2000/math/blob/2fa9d111424e754f3ba36a81ea206695a49f51a8/05-knowledge/results/nemenyi_sibling_two_error_exact_small_budgets_and_balanced_bch_20261212.md) uses exact zero-sum shortening in a different observer; here the shortening target is independence and a dual with no very light word, and physical balance is repaired separately.

The finite checks here exercise the numerical threshold comparison, small support types, and Hamming reserve mechanism. They do not replace the asymptotic arguments.

```js
const ok=(v,m)=>{if(!v)throw Error(m)};
let bounds=0,graphs=0,toggles=0;
for(let m=3;m<=250000;m++){let j=Math.floor(Math.sqrt(m/3));ok(Math.ceil((7-m)/2)+2*j<=Math.ceil((6-2)/2)+2,"support-sensitive distance");ok(Math.ceil((8-m)/2)+2*j<=Math.ceil((7-2)/2)+2,"opposite parity");bounds++}
for(let n=3;n<=7;n++){const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);const d=new Uint8Array(n);let m=0;for(let i=1;i<1<<E.length;i++){const bit=i&-i, p=31-Math.clz32(bit), [a,b]=E[p],on=!!((i^(i>>>1))&bit);d[a]+=on?1:-1;d[b]+=on?1:-1;m+=on?1:-1;if(m>10||d.some(x=>x&1))continue;const minCross=m===3?10:m===4?12:6;if(!d.includes(2))ok(m===10&&d.filter(x=>x===4).length===5,"K5");ok(m+minCross>=11,"read distance");graphs++}}
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(let q=3;q<=4;q++){const N=1<<q,L=[];for(let x=0;x<1<<N;x++){if(pop(x)&1)continue;let a=0;for(let i=0;i<N;i++)if(x>>i&1)a^=i;if(!a)L.push(x)}for(let j=0;j<40;j++){const E=[],W=L.slice();for(let i=0;i<L.length;i++)if((37*i+19*j)%83===1&&E.every(k=>pop(L[k]^L[i])>=5)){E.push(i);W[i]^=1<<((i+j)%N);toggles++}for(let a=0;a<W.length;a++)for(let b=a+1;b<W.length;b++)ok(pop(W[a]^W[b])>=3,"one protected edit");}}
console.log({bounds,graphs,toggles});
```
