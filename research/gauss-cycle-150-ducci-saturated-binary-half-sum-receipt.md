# Pass 165/223 — a genuine missing binary bit, exactly recovered by two half-sum prime receipts

Manifest 000150 title only. Independent continuation of [16×8 third-trace code](https://github.com/eliottcassidy2000/math/commit/cf1931647069ee4036e079ba28e188f1f8655da9). The large-field full-spark code has a surprisingly different binary shadow. To read it correctly we must first saturate the integer relation lattice, then impose the real sign. The result exactly implements Eliott's earlier idea of recovering a bit missed by two lattice reductions.

## Saturation first
The eight rational kernel relation vectors from pass164 form integer columns R in Z^7934. Only 125 rows are nonzero. Their span lattice can be proper in the full integer kernel. Use row Hermite basis H of the row lattice of R; this exact upper triangular H is:
[["1","583","709","995","145","955","1291","469"],["0","1266","1266","633","0","1266","1266","1266"],["0","0","3798","0","0","0","0","0"],["0","0","0","1899","0","0","0","0"],["0","0","0","0","1266","0","0","0"],["0","0","0","0","0","1899","0","0"],["0","0","0","0","0","0","3798","0"],["0","0","0","0","0","0","0","3798"]]
Its index (determinant) is 316651990250334183833952, with diagonal 1,1266,3798,1899,1266,1899,3798,3798. The saturated kernel basis is R H^(-1). Indeed the condition Rx integral is equivalent to Hx integral because their rows generate the same integer lattice, so writing x=H^-1 y for y in Z^8 captures every integral kernel point. The HNF can be reproduced by Euclidean unimodular row elimination from left to right, then reducing all entries above each pivot modulo the positive pivot:
```js
// A is the array of nonzero rows of R, entries BigInt.
for(let j=0;j<8;j++){let i=j;while(i<A.length&&!A[i][j])i++;[A[i],A[j]]=[A[j],A[i]];
for(let u=j+1;u<A.length;u++)while(A[u][j]){let q=A[j][j]/A[u][j];A[j]=A[j].map((x,k)=>x-q*A[u][k]);[A[u],A[j]]=[A[j],A[u]];}
if(A[j][j]<0n)A[j]=A[j].map(x=>-x);}
let H=A.slice(0,8);
for(let j=0;j<8;j++)for(let i=0;i<j;i++){let q=H[i][j]/H[j][j];if(H[i][j]%H[j][j]<0n)q--;H[i]=H[i].map((x,k)=>x-q*H[j][k]);}
```
Reading any old row r in saturated coordinates means solving xH=r; exact forward substitution yields the following integer rows of third-trace valuations:
[{"p":449,"row":["42318","-19352","-1485","-15714","-4839","-8465","-7900","1203"]},{"p":317,"row":["-1194","543","38","446","136","237","224","-31"]},{"p":29,"row":["-236778","108320","8324","87889","27082","47346","44204","-6789"]},{"p":23,"row":["513584","-234944","-18102","-190621","-58750","-102735","-95871","14718"]},{"p":1733,"row":["0","-3","1","1","0","2","1","1"]},{"p":431,"row":["-23094","10544","827","8579","2635","4638","4315","-659"]},{"p":7,"row":["38652","-17670","-1366","-14351","-4418","-7739","-7217","1101"]},{"p":179,"row":["45702","-20891","-1617","-16968","-5224","-9154","-8534","1301"]},{"p":569,"row":["0","0","0","0","-1","0","0","-1"]},{"p":337,"row":["10758","-4925","-384","-3990","-1232","-2152","-2006","309"]},{"p":37,"row":["-229747","105066","8129","85282","26272","46013","42886","-6568"]},{"p":149,"row":["-50190","22951","1774","18632","5739","10048","9370","-1434"]},{"p":2,"row":["847598","-387726","-29863","-314615","-96964","-169569","-158225","24291"]},{"p":53,"row":["-43848","20046","1550","16279","5012","8780","8187","-1251"]},{"p":67,"row":["-14514","6626","517","5391","1658","2912","2712","-406"]},{"p":71,"row":["30888","-14128","-1086","-11466","-3530","-6179","-5766","885"]}]
This removes the spurious rank losses at primes dividing the old basis index.

## Real signed sublattice and its binary shadow
The negative-square-trace sign row in saturated coordinates is
["-83058","38053","2897","30805","9521","16554","15500","-2410"].
Modulo2 this has mask30, i.e. positions 2,3,4,5. Signed differences satisfy this linear character=0 mod2. The signed kernel is therefore an index-two sublattice. A basis uses 2e_2 in place of e_2 and e_j−e_2 instead of e_j for the other odd-sign positions. On this basis every ordinary integer read of the doubled coordinate has even coefficient, so ordinary parity reads can never see its parity. Direct GF(2) elimination of the 16 rows gives unsigned rank8, signed rank7; the signed shadow has exactly one missing direction, the doubled second-coordinate bit. No missing dimension exists over odd characteristics merely from this index.

The exact unique shortest sum of present valuation rows giving the sign character mod2 consists of *the two named primes149 and67*. Check from the table:
row149 + row67 ≡ sign row mod2.
No single row has that parity; exhaustive xor of the 2^16 subsets has exactly this one size-two representation. Hence their sum is even on every signed difference. The normalized read
( v_149(tr(M³)) + v_67(tr(M³)) )/2
on differences is integral. Its coefficient on doubled coordinate2 is 22951+6626=29577, odd. Adding this one parity read to the 16 ordinary parities restores the full rank8. Equivalently, on actual profiles in the same signed base fiber one can take the integer floor of half the sum: the two raw sums have the same parity, so their floor difference equals half their difference. This shows exactly which higher bit a binary reduction discards and which pair recovers it. No rational normal-closure guess is involved.

The unsigned binary code has minimum distance1 (one nonzero input achieves it); the signed quotient's nonzero image also has minimum weight1. Thus rank restoration is not the same as fault tolerance. For this same saturated bank over odd fields, exact minimum distances are 3 at F3, 5 at F5, 6 at F7, 8 at F89 and F211; the F1000003 distance remains9. Rank8 is retained in all these odd fields. These finite distances come from the largest rank-deficient subset of the 16 rows (min distance=16−that size), using exact modular elimination. In particular the small characteristic arithmetic is genuinely different from merely reducing an unsaturated rational basis.

Archive roots: [stable missing bit and prime-only mixed trace](https://github.com/eliottcassidy2000/math/commit/64f47ccc46749c4ea3a1588ad5d9cef72ce2619b), [doubled Dynkin converse congruences](https://github.com/eliottcassidy2000/math/commit/bab1c6f867ce405c76c215bb33b7f61b33330e9d), [Fermat sparse saturation quotients](https://github.com/eliottcassidy2000/math/commit/f4c87d87159cae8b484570127d86617f651e85ac). This is an explicit arithmetic instance of the user's double-lattice/normalized trace idea and Shannon's read budget. Next find how many distinct half-sum receipts can protect this last bit against errors.
