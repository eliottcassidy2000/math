# Seven names need exactly 12 signed quartet reads for one lie

In the [fixed signed quartet model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4f0480e1b501ea4f64167bb6ab7d5e00bcf9f992/sources/split-witt-full-quartet-register-exact-fault-distance.md), the minimum is **12** distinct quartets. This extends the [six-name nine-read optimum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1c3906bc307ca3a8270e4d46abffac842c74a57d/sources/split-witt-six-mark-optimal-noisy-quartet-banks.md). At seven, the pair-collision test alone falsely accepts an 11-read design that cannot even decode cleanly.

## Why 11 fails

Each pair must appear at least three times: otherwise an isolated local pair collision gives distance below three. Counting pairs costs at least ceil(21·3/6)=11 quartets. At 11 reads, the graph of excess pair incidences has exactly three edge units. Each vertex has excess degree divisible by three (three times its quartet incidence minus 18). It follows that one pair ab appears six times and all others appear three times.

There are six quartets containing ab and one apiece containing a or b alone. The latter two use the same outside triple S: compare occurrences of ax and bx for each outside x. Write T for the other two names. The three outside-only quartets omit each s∈S once, since each outside name has degree six, a member of S is in two ab quartets and both single-anchor quartets, and a member of T is in three ab quartets and neither single-anchor quartet. Counting outside pairs now forces the six ab quartets to be precisely {a,b,s,t} for s∈S,t∈T. A pair inside S already appears in three of the other quartets and so does the pair inside T.

Compare the equal-length local single splits T | (S∪{a,b}) and (T∪{a,b}) | S. On an ab quartet the indicated sides have one and three names, so the two reports are zero. On a single-anchor quartet their sizes are zero and one. On each outside-only quartet the 2|2 splits agree exactly. These are genuinely distinct split trees realized over any prime p≥7 by one depth-one residue clade. Thus the only 11-bank that passes the pair test cannot distinguish them.

## Twelve suffice, even on the linear pair-weight space

Use the following explicit bank. Its two rows per symbol are differences of pair sums. After each two-report deletion the rank is 14 modulo 2 and hence at least 14 over Q. The dimension of the unrestricted pair weights modulo vertex gauges is 21−7=14; therefore no difference can be confined to two reports.
```js
const B="1245 1345 0235 0345 0136 0124 0146 3456 2346 1236 0256 1256".split(" ").map(s=>[...s].map(Number));
const P=[];
for(let i=1;i<7;i++)for(let j=i+1;j<7;j++)P.push([i,j]);
function row([a,b,c,d]){
 const bit=(i,j)=>i===0?0:1<<P.findIndex(([u,v])=>i===u&&j===v);
 return [bit(a,b)^bit(c,d)^bit(a,c)^bit(b,d), bit(a,b)^bit(c,d)^bit(a,d)^bit(b,c)];
}
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++){
 const basis=[];let r=0;
 for(let h=0;h<12;h++)if(h!==i&&h!==j)for(let x of row(B[h]))while(x){
   const t=31-Math.clz32(x);
   if(basis[t])x^=basis[t];else{basis[t]=x;r++;break}
 }
 if(r!==14)throw Error([i,j,r]);
}
```
The frame gauging away row 0 accounts for its omitted columns. The remaining constant off-anchor weights are still a gauge over Q. This is a fixed, local, named-tree readout result, not a comparison between primes.
