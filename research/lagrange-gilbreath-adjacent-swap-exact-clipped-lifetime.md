# Exact clipped parity lifetime of an adjacent swap

The [68-gap cap-seven ledger](https://github.com/eliottcassidy2000/math/blob/a08e5f8b25f04e4ea15017f3add9a6ce17de425d/research/lagrange-gilbreath-68-gap-quarter-wall-parity-switch-ledger.md) used three specific Pascal rows to explain the extinction depths of visible individual swaps. Here is a closed rule for **every** width and swap position. It also gives the full 67-gap and 66-gap ledgers from the actual-exclusion catalogs.

Let the binary input have width n, and exchange unequal bits in zero-based slots i,i+1, with 0≤i<n−1. Put a=i+1, b=n−i−1. Let H be the number of binary digits of a AND b, setting H=0 if the AND is zero. The first completely invisible depth is exactly

    T = (a OR b) OR (2^H−1).

Depth n is allowed in this convention and denotes the empty row. Before depth T there is always at least one differing coefficient; from T onward none remain.

## Proof

At depth d, a difference at output slot j is binomial(d+1,a−j) modulo two. Put k=a−j and l=d+1−k. There is an admissible output slot precisely when 0≤k≤a and 0≤l≤b; odd binomial coefficient further requires k AND l=0. Thus the largest d+1 still visible equals the largest carry-free sum k+l under those two upper bounds. Equality of rows is absorbing under adjacent XOR, so that largest d+1 is also the first invisible depth.

If a AND b=0, take k=a,l=b. Otherwise consider the highest overlapping bit h=H−1. Above h a and b have disjoint binary prefixes. A carry-free choice cannot exceed their OR on this prefix: reading downward, matching a bit 1 while both bounds remain tight forces the unique operand with that bit available to take it, and a common zero cannot become 1. At h, keep the bit in one operand and clear it in the other. Fill every lower bit in the operand that just became slack and clear every lower bit in the other. This attains all ones from h down, which is optimal.

## Near-extremal cap-seven census

As in the previous ledger, read the parity of one quarter of the full-gap absolute-difference wall. For odd half-gaps the initial preparatory bit is ((g−1)/2) mod 2. A swap of equal preparatory bits is invisible from depth zero even if its half-gaps differ.

| Gaps | Admissible words | Initially invisible | First invisible at 63 | First invisible at 65 | First invisible at 66 | First invisible at 67 |
|---:|---:|---:|---:|---:|---:|---:|
| 68 | 3,904 | 3,520 | 3,488 | 0 | 0 | 1,664 |
| 67 | 6,832 | 6,014 | 5,024 | 0 | 0 | 1,722 |
| 66 | 23,272 | 26,712 | 18,712 | 532 | 4,864 | 0 |

For verification take the word generator and prime filters from the [six-phase atlas replay](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md), changing only the input length. At each length discard paths filling any residue system mod 29 through 67; this is the same admissible catalog as the [67-gap](https://github.com/eliottcassidy2000/math/blob/37bfb588a5d8ccd501915f1bab5eeceb24370cd1/research/hadamard-gilbreath-cap-seven-67-excluded-through-10e21.md) and [66-gap](https://github.com/eliottcassidy2000/math/blob/166e81797a53698203327e0b85a5ca968fc72dd9/research/hadamard-gilbreath-cap-seven-66-excluded-through-10e20.md) sieves use before imposing actual primality. Count unordered swap edges in the word space, not phase lifts; a word may have multiple start phases at length 66.

The bit rule was checked by direct XOR propagation for every slot and input width from 2 to 120. This is a finite-window equivalence for parity only; it does not show that a swapped word consists of consecutive primes.

```js
function lifetime(a,b) {
 let h=0;
 for(let x=a&b;x>0;x>>=1)h++;
 return a|b|((1<<h)-1); // replay uses widths <=120
}
function census(words) {
 const g=w=>w.slice(1).map((x,i)=>(x-w[i])/2);
 const G=words.map(g), A=new Set(G.map(w=>w.join(","))), out={};
 for(const a of G)for(let i=0;i<a.length-1;i++)if(a[i]<a[i+1]){
  const b=a.slice();[b[i],b[i+1]]=[b[i+1],b[i]];
  if(!A.has(b.join(",")))continue;
  const d=(a[i]^a[i+1])&2?lifetime(i+1,a.length-i-1):0;
  out[d]=(out[d]||0)+1;
 }
 return out;
}
```

## Integer wall cross-check

[The local four-step integer reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md) motivates an independent test on the two near-maximal catalogs. At depth four the half-gap integer rows equal twice the corresponding bit rows in **every** admissible word of lengths 66 and 67. Therefore from that depth onward the lifetime formula is exact for the whole integer rows on these catalogs. For initially parity-invisible edges, direct integer iteration splits them as follows:

| Length | First integer equality at depth 1 | First integer equality at depth 3 |
|---:|---:|---:|
| 67 | 2,774 | 3,240 |
| 66 | 10,534 | 16,178 |

For replay use the same edge loop. For each edge with lifetime zero, copy the two half-gap words and replace each on every step with its adjacent absolute differences, stopping at equality. Independently apply four such differences to every input, and compare elementwise with the corresponding four-XOR row multiplied by two. The latter check is enough for all initially parity-visible edges, since absolute differences on {0,2} are twice XOR.
