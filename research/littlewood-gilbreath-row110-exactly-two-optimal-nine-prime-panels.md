# Exactly two nine-prime zero-query panels attain the optimal maximum 1409

The [unconditional lower bound](https://github.com/eliottcassidy2000/math/blob/7ac17f88ddb02ad11702934bbe01e9e97965a648/research/gauss-gilbreath-nine-test-panel-sharp-1409-cutoff.md) and [decision-diagram upper certificate](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) give nine tests with largest prime 1409. The entire optimal family at that ceiling has **two** panels. Its fixed core is

    {3,5,13,43,47,67,1223,1409},

and the last test is **either 761 or 1237**. Both independently recover the identical entire row 110 from the bands, parity and start 3, with no exact reads or supplied endpoints. Neither claims indefinite renewal.

## Candidate enumeration

Take the 17 exact-row false completions which pass mod 3 in [the all-distance two-edit census](https://github.com/eliottcassidy2000/math/blob/1e8e79f2dac05d8600a6d32644f87fce435806a0/research/lagrange-gilbreath-global-two-edit-wheel-beyond-radius-twelve.md). Add the following two same-span false tapes. Indices of both the raw input and seed are zero-based. Outside the indicated word no raw gap changes.

| First changed raw index | Endpoint primes | Original half-gaps | Alternate half-gaps | A changed seed cell |
|---:|---|---|---|---|
| 104066 | 1,357,163 and 1,357,351 | (10,5,4,66,2,7) | (8,5,4,66,2,9) | 103959: 1→3 |
| 106284 | 1,388,483 and 1,388,623 | (52,3,5,10) | (54,3,5,8) | 106262: 0→2 |

In the first tape the changed candidate primes are 1357179,1357189,1357197,1357329,1357333 (the last is prime). In the second they are 1388591,1388597,1388607. Factoring the proper composite candidates gives the last two complete rejection lists in the replay. The first new list is disjoint from eight of the older lists, furnishing a nine-test lower bound independently of requiring 3 and 5. Enumerating hitting sets of size at most nine for all 19 lists with cutoff 1409 gives precisely the two displayed candidates; with cutoff 1408 it gives none. This is a finite necessity test on a subset of false full tapes.

## Sufficiency and the size of the residual family

The 761-panel was previously verified. For 1237, run Shannon's `addWheel([3,5,13,43,47,67,1223,1237,1409])`. The exact decision diagram has zero nonconstant cells at row 110, maximum 2; all earlier leading checks pass and row 112 has maximum 1. It uses 1,668,217 canonical IDs and 5,637,080 nonterminal operations. Since the reference prime tape survives both panels, the two common seeds are identical.

The 1237-panel leaves **26,112** independent ambiguous blocks, **69,398** ambiguous raw sites and approximately **2^35181.736** compatible tapes. A farthest such tape differs from the observed one in **56,536** raw magnitudes. These are computed by splitting at singleton wheel layers, multiplying the block path counts, and summing the largest Hamming distance in each block. For comparison, the [761-panel](https://github.com/eliottcassidy2000/math/blob/ff67990f8bc226163d4a842d747296a9ec53913b/research/euler-gilbreath-nine-ten-wheel-exact-fiber-and-diameter.md) has approximately 2^35162.176 tapes and maximum distance 56,512. This is a sharp classification at the least largest prime, not a count of all nine-prime panels with no maximum bound.

```js
const F=[[17,43,2593],[5,19,67,1489,379097],[5,7,11,19,67,103,151,239,1489,12553,379097],[19,67,1489],[19,67,151,1489,12553],[7,11,19,67,103,151,239,1489,12553],[5,75821],[17,101,1171,1409,1427],[71,1409,1427,28319],[13,154667],[47,179,239],[67,317,6343,30011],[761,1237,2251,3659],[1223,2549],[7,43,10357],[47,83,113,587,37561],[5,47,83,113,587,37561,124703],[3,19,37,61,1171,12227,452393,452443],[3,7,11,29,163,211,1217,1451,6581]];
const guards=[6,8,9,11,12,13,14,15,17].flatMap(i=>F[i]);
if(new Set(guards).size!==guards.length)throw Error("nine disjoint lists");
function atMost9(M){
 const out=new Set(),P=[];
 function rec(U){
  if(!U.length){out.add(P.slice().sort((a,b)=>a-b).join(","));return;}
  if(P.length===9)return;
  U=U.slice().sort((a,b)=>a.length-b.length);
  for(const p of U[0]){P.push(p);rec(U.filter(a=>!a.includes(p)));P.pop();}
 }
 rec(F.map(a=>a.filter(p=>p<=M)));return [...out].sort();
}
const expected=["3,5,13,43,47,67,1223,1237,1409","3,5,13,43,47,67,761,1223,1409"].sort();
if(atMost9(1408).length||String(atMost9(1409))!==String(expected))throw Error("census");
```
