# A Gilbreath unit wall can first fail at the last cell

[Hardy's permanent-unit obstruction](https://github.com/eliottcassidy2000/math/blob/cd559218bb0a17e7d69ab7e7391979b33268253c/research/hardy-gilbreath-unit-wall-mark-hidden-apex-all-moduli.md) retained the wall modulo any m. Here one can retain the **exact integer wall at every proper depth**, and the two tapes also share a pinned ordered deck of width about 30% of their total depth. In the binary case the leading wall is literally 1 at every visible depth; the hidden apex can be 1 or 5. These are synthetic positive gap tapes, not actual primes.

## The witness and the amplification

Use the two coarse tapes
     
    A = (0,1,1,1,3,1,7,1,1,1,1),
    B = (0,1,1,1,1,3,1,7,1,1,1).
     
Their left columns are (0,1,1,1,1,1,1,1,1,1,3) and (0,1,1,1,1,1,1,1,1,1,1), by eleven-row replay. Let L≥2 be a power of two and U_L insert L−1 zeros between coarse sites. For any m≥2 and any unit 1≤h<m set

    X = (m−h, m+m U_L(A)),
    Y = (m−h, m+m U_L(B)).

Both have 10L+2 positive entries, independent alphabet bound 8m, and the same ordered decks through width 3L+1 with both ends pinned.

For the deck, view both padded tapes as a common periodic background (coarse nonzero entries are all 1 before scaling, with the initial coarse 0 and the prepended marker fixed), except for the two spikes at coarse sites 4 and 6 in A, shifted to sites 5 and 7 in B. Any window of length at most 3L+1 meeting a spike translates by L to the corresponding window of the other tape. There is no clipping at either end, the translated window cannot contain the initial marker or coarse zero, and the background inside agrees. This translation also preserves the multiset of the background windows removed, so the remaining windows agree in multiplicity. At width 3L+2 the pinned suffix includes the last spike of B but not A, which distinguishes the tapes. This is a sharp cutoff for the exhibited pair, not a universal optimality claim.

## Why the entire proper wall is equal

By [Fermat's nonlinear dyadic dilation law](https://github.com/eliottcassidy2000/math/blob/96ad7679b37cf0d08e41ef25e0a4f092ab829db7/research/fermat-gilbreath-dyadic-nonlinear-zero-insertion-deck-height.md), L difference steps on U_L(T) give U_L(DT), where D is one absolute-difference step. At intermediate depths r<L the left endpoint stays the coarse first value, since the next possible nonzero input lies L sites away. Equivalently, the disjoint single-spike Pascal pulses at depth L−1 are constant on their respective supports (every coefficient in Pascal row L−1 is odd), and the next step takes exactly their neighboring seam differences.

The first update of the marked wall is h. Its driver right afterward is zero until depth L, and then m throughout the nine complete positive plateaux, each of even length L. The update at driver m swaps h and m−h and returns to h after each plateau. Thus the proper walls agree at every integer entry, never exceed m, and are units mod m. At the very last update the driver is 3m for X and m for Y, giving apices 3m−h and m−h. In particular X first exceeds 2m at the last cell and Y never does. The entire triangles agree mod m: off the leading wall everything is divisible by m, and the two final wall values differ by 2m.

For m=2 the first gap is 1, all following gaps are even, and the common leading wall is exactly 1 until the final cell. The all-one wall and the terminal failure give the same proper-column evidence. The constructed gaps do **not** come from consecutive primes: already the long block of repeated even gaps encounters wheel obstructions. This rules out an observer based solely on the proper wall, the fixed-precision triangle and the specified decks, not an argument using arithmetic information on the prime tape itself. It is a first-violation comparison in the sense of the [marked Young boundary](https://github.com/eliottcassidy2000/math/blob/018c4abaef96345ed9c30eab181210a4166595ee/research/weil-gilbreath-common-word-exact-conflict-cutoff.md); the markers do not move.

## Exact replay

The following checks 95 parameter choices, checking 1,325,535 residue cells, all proper wall entries and every claimed deck width.

```js

const A=[0,1,1,1,3,1,7,1,1,1,1],B=[0,1,1,1,1,3,1,7,1,1,1];
function tri(x){
 const out=[x];while(x.length>1){x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));out.push(x)}return out;
}
function unitTape(x,m,h,L) {
 const a=Array(L*(x.length-1)+1).fill(m);x.forEach((v,i)=>a[L*i]+=m*v);return [m-h,...a];
}
function deck(x,k) {
 const w=[];for(let i=0;i+k<=x.length;i++)w.push(x.slice(i,i+k).join(","));
 return [x.slice(0,k-1).join(","),k>1?x.slice(1-k).join(","):"",w.sort().join(";")].join("|");
}
let cells=0,runs=0;
for(const m of [2,3,4,5,7,8,9,12,25,32])for(const h of new Set([1,m-1]))for(const L of [2,4,8,16,32]){
 const p=unitTape(A,m,h,L),q=unitTape(B,m,h,L),r=tri(p),s=tri(q),end=r.length-1;
 for(let k=1;k<=3*L+1;k++)if(deck(p,k)!==deck(q,k))throw Error("deck");
 if(deck(p,3*L+2)===deck(q,3*L+2))throw Error("cutoff");
 for(let j=0;j<r.length;j++){
  if(j<end&&(r[j][0]!==s[j][0]||r[j][0]>m))throw Error("early");
  for(let i=0;i<r[j].length;i++){if((r[j][i]-s[j][i])%m)throw Error("trace");cells++}
 }
 if(r[end][0]!==3*m-h||s[end][0]!==m-h)throw Error("apex");
 if(m===2&&(s.some(row=>row[0]!==1)||r.slice(0,-1).some(row=>row[0]!==1)||r[end][0]!==5))throw Error("prime-wall analogue");
 runs++;
}

console.log({cells,runs});
```
