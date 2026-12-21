# Two lies, only three rows: exactly sixteen reads

On [the verified 128-lane depth-25 prime fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), allow no rereads and stop at depth 27. Exactly **16 fixed reports** correct two wrong bits. This differs from the [16-read systematic bank at depth 30](https://github.com/eliottcassidy2000/math/blob/4f8237638b44806df4f3f8b416911ca01c19af88/research/cauchy-gilbreath-depth25-systematic-two-lie-sixteen-depth30.md): the new bank retains only five original phase reads and stops three rows sooner. [Fifteen deeper physical reads](https://github.com/eliottcassidy2000/math/blob/67a8ec4bc6f6df8a016c30c63bc8f67a28e1a413/research/gilbreath-two-lie-optimal-fifteen-read-physical-bank.md) remain possible.

Use these zero-based positions:

    depth 25: 0,1,3,5,6
    depth 26: 1,3,4,6,7
    depth 27: 0,2,4,5,7,10.

Direct enumeration of all 127 nonzero even phase differences gives minimum distance five. Positions 2 and 10 in depth 27 are distinct actual cells, although on the periodic parity fibre they read the same linear form. This is not a cell reread.

## A parity obstruction stops the 15-read bank

Let A,B,C count the singleton reads, adjacent-pair XORs and separation-two XORs, respectively, and let q=A+B+C. The all-one phase difference forces A≥5. Sum distances over the eight adjacent two-phase flips. A singleton distinguishes two of these flips, an adjacent XOR distinguishes two, and a separation-two XOR distinguishes four. The sum is 2q+2C≥40. On the eight separation-two flips the analogous sum gives 2q+2B≥40. Thus q≥15. At q=15, necessarily A=B=C=5, and *every* adjacent and separation-two flip has distance exactly five.

Let e_i be the number of selected checks containing phase i, with read multiplicity. The distance on flip {i,j} is congruent to e_i+e_j mod 2 because rows containing both phases contribute twice. Adjacent-pair distance five forces the parity of e_i to alternate around the cycle. Separation-two pairs thus have even distance, contradicting distance five. This rules out every 15-read bank even if physical repetitions were allowed; no combinatorial search is needed for the lower bound.

The same sums use 5h in place of 40 for even h≥8. They imply q≥ceil((5h+5)/3), strict when (5h+5)/3 is integral, by the same parity contradiction at equality. Thus on h=2^m with m odd ≥3 the bound is (5h+8)/3. This is an early-row lower bound in the parity model; it does not claim attainment at larger widths or prime witnesses there.

## Exact certificate

```js
const rows=[[0,1,3,5,6],[1,3,4,6,7],[0,2,4,5,7,10]];
const pop=x=>x.toString(2).replaceAll("0","").length;
const masks=rows.flatMap((K,s)=>K.map(k=>Array.from({length:s+1},(_,t)=>t)
 .filter(t=>(s&t)===t).reduce((a,t)=>a^(1<<((k+t)%8)),0)));
let d=99;
for(let x=1;x<256;x++)if(!(pop(x)&1))
 d=Math.min(d,masks.reduce((a,m)=>a+(pop(m&x)&1),0));
if(d!==5||masks.length!==16)throw Error([d,masks.length]);
```

This corrects parity reports from the finite bulk prime fibre. It does not determine integer heights or the leading Gilbreath wall.
