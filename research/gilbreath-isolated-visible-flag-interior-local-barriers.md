# A finite local barrier for a lone visible Gilbreath flag in the interior

A flag at time t and edge i is max(0,x_t(i)−x_t(i+1)) under integer absolute differences. Fix a seed of length 2h+1, and ask for exactly one flag visible modulo M before time h, with residue 1 at (h−1,j). The [left-endpoint repair](https://github.com/eliottcassidy2000/math/blob/fdf15d27fac885e216f1d7848298c971a06719a2/research/gilbreath-endpoint-single-visible-flag-exact-height.md) did not say whether that cheap height extends into the interior. It does not, even modulo 2.

**Result.** For h≥5 and 2≤j≤h−1 any such mod-two tape has height at least four. For h≥8 the same positions need at least five. These bounds use finite local tests, but apply at arbitrarily large h. In contrast, mod two a height-two tape works for j=0, j=1 or j=h at every depth h≥2. In particular these three are exactly the positions supporting height two for h≥5.

## Endpoint and near-endpoint constructions

At the right endpoint j=h, put M−1 at source 2h and M at source h; all other entries are zero. The left prefix evolves independently of the rightmost entry. Divided by M it contains one binary pulse at distance h−1 from its right boundary. That boundary is zero before depth h−1 and M at depth h−1. The right endpoint keeps value M−1 before that meeting, with its only visible flag a drop of one at depth h−1. All prefix flags are multiples of M. Below height M all invisible flags must be literally zero; the [literal height bound](https://github.com/eliottcassidy2000/math/blob/77f23e2a1ab4cb664e3aedfcff2e32975f076a27/research/gilbreath-single-early-flag-exact-height-barrier.md) then applies unchanged. Consequently the exact right-endpoint minimum is min(M, binom(2h,h−1)−1).

To get j=1 modulo two, shift the left-endpoint construction one position right, prepend a zero, and use a zero tail to the required length. The shifted endpoint stays one through depth h−1. The prepended coordinate alternates zero and one during those depths, so it adds no descending flag. The nominated drop is the same as before. This argument uses M=2 at the neighbor of the newly prepended cell.

## Why a short crop rules out an arbitrarily late interior flag

Suppose j has two cells available to its left and one beyond the drop's right cell at time h−1. Start at time h−d, take the d+4 cells beginning at index j−2, and form their ordinary difference triangle. Its final early flag must be at time d−1, edge 2, with no other early odd flag. All these comparisons are the original named comparisons, by locality. The local maximum is at most the original seed height since differences of nonnegative values do not increase the maximum.

The following exact finite counts are for that d+4-cell crop, by available alphabet:

| d | max 2 | max 3 | max 4 | max 5 |
|---|---:|---:|---:|---:|
| 4 | 1 | 10 | 137 | 450 |
| 5 | 0 | 0 | 51 | 260 |
| 6 | 0 | 0 | 17 | 78 |
| 7 | 0 | 0 | 9 | 39 |
| 8 | 0 | 0 | 0 | 9 |

Take d=5 and d=8 to get the uniform-depth barriers. The values 4 and 5 attained in short crops are not asserted attainable on arbitrary full tapes. One can translate the same local proof to other moduli, but the explicit zero counts here are binary.

### Complete finite replay

Keep just the newest value on each active row. Extending the source by v produces exactly one new adjacent comparison per active row. The code prunes only when that named flag has the wrong parity and otherwise visits every source word exactly once.
```js
function count(d,B) {
  let out=0;
  function rec(k,diag) {
    if (k===d+4) {out++;return;}
    for (let v=0;v<=B;v++) {
      let z=v, next=[v], ok=true;
      for (let t=0;t<diag.length&&t<d;t++) {
        const want=+(t===d-1 && k-t-1===2);
        if (Math.max(0,diag[t]-z)%2!==want) {ok=false;break;}
        z=Math.abs(diag[t]-z);
        if (t+1<d) next.push(z);
      }
      if(ok) rec(k+1,next);
    }
  }
  rec(0,[]);
  return out;
}
for(let d=4;d<=8;d++) console.log(d,[2,3,4,5].map(b=>count(d,b)));
```

## Actual consecutive-prime witnesses

A sieve through 12,000,000 also gives interior examples with exact selected drop 1. Testing all complete half-gap windows and requiring 2≤j≤h−1, the deepest matches found before the first empty depth were:

| M | h | matching windows | first and last prime of one witness | j | max half-gap |
|---|---|---:|---|---:|---:|
| 2 | 7 | 1 | 686027 to 686177 | 6 | 15 |
| 4 | 4 | 1 | 11236573 to 11236751 | 3 | 27 |
| 8 | 3 | 4 | 4411369 to 4411447 | 2 | 11 |

For the mod-two witness the half-gap tape is [1,5,1,5,3,15,1,5,9,7,5,1,3,12,2]. No interior windows matched in this prefix at (M,h)=(2,8),(4,5),(8,4). These are finite findings, not a claimed law for later primes. The computation addresses isolated visible flags, not the large-gap, long-parity-run or odd-divisibility estimates in the [deterministic Gilbreath analysis](https://arxiv.org/abs/2607.08712). The next structural question is whether the least interior height must diverge with depth or merely reaches a moderate constant.
