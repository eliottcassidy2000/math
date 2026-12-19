# Gap caps 10 and 12: six actual Gilbreath zero contacts

Using the [cap-four first-hit model](https://github.com/eliottcassidy2000/math/blob/32265c1f07698d9aec26bc3e3d7dc81caa1b33e8/research/gilbreath-cap-four-prime-right-edge-five-contacts.md) and the [minimal residue wheel](https://github.com/eliottcassidy2000/math/blob/29e8dda550e0844b69ea6c05438a3a309d6d4fa2/research/hardy-gilbreath-cap-four-seven-contact-minimal-prime-wheel.md), allow half-gaps up to C=5 or 6. Starts are actual primes above 3. A q-contact word has the jointly optimal positive first-hit bank followed by 2(q−1) unit drivers, as before. The geometry is the [marked-register distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md): right-edge drivers are not the original gaps.

**Actual six-contact witness with gap cap 10:** the primes in the complete interval [541,617] are
```
541 547 557 563 569 571 577 587 593 599 601 607 613 617
```
The half-gaps are 3533135331332. The optimal launch bank is (2,1,1), and the edge continues with ten unit drivers, giving six contacts for each of launches 1 through 4. This witness was checked by sieving all integers in the interval. In the sieve through 4,000,000, neither cap 10 nor cap 12 reached seven contacts. That finite exclusion is not global.

**Global caps and sharp local obstructions.** The exact first-hit launch caps on actual consecutive primes are
* C=5: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12. The extremal witness is 127 through 149, half-gap word 2315, edge 5421.
* C=6: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 17. The extremal witness is 3313 through 3343, half-gap word 32316, edge 65321.

Every listed cap was realized in the sieve through 4,000,000. Both caps have first-hit bank length at most five: a length-t bank has total at most ∑(j=0..t−1) min(C,2^j), whereas depth optimality requires at least 2^(t−1). They first conflict at t=6 and continue to conflict. The residue sieve has the following counts of words by q:
```
C=5: 25, 45, 74, 104, 163, 272, 266, 407, 390, 334, 480, 164, 224, 208, 0
C=6: 79, 207, 434, 850, 1594, 2550, 3590, 4599, 5850, 6759, 7047, 5750, 5267, 4346, 3973, 1941, 1160, 861, 547, 232, 3, 0
```
Thus q=15 and q=22 are excluded respectively. Every longer word would contain an excluded right suffix. The wheel tests every prime at most the number of candidate offsets. Small exceptional starts, up to 48 (more than enough for either exclusion), were checked directly in the prime sequence and never exceeded three contacts at these caps. There are 208 admissible fourteen-contact words at C=5 and three admissible twenty-one-contact words at C=6. Those extremes are local; their actual consecutive-prime realization would follow from Dickson after CRT isolation of unwanted positions, as in the cap-four source.

## Reproduction

If E represents the edge of an initial word and d is appended on its right, compute J_0=d, J_(i+1)=|J_i−E_i|. This incremental formula makes each edge evaluation quadratic rather than repeatedly summing triangles. For the residue sieve start with all words of length 1–5 with valid banks, then prepend two digits at every stage, retaining the suffix bank and checking the whole residue wheel.

```js
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
function update(E,d) {
 let J=[d];for(const x of E) J.push(Math.abs(J.at(-1)-x));
 return J;
}
function good(w) {
 return P.filter(p=>p<=w.length+1).every(p=>{
   let r=0,S=new Set([0]);
   for(const h of w) S.add(r=(r+h)%p);
   return S.size<p;
 });
}
function cap(b) {
 let N=0;for(const d of [...b].reverse()){if(d<1||d>N+1)return 0;N+=d;}
 return (N>=2**(b.length-1)&&N<2**b.length)?N:0;
}
for(const C of [5,6]){
 let W=[];
 function visit(w,b){
   if(w.length&&cap(b))W.push([w,b]);
   if(w.length===5)return;
   for(let d=1;d<=C;d++){const v=[...w,d];if(good(v))visit(v,update(b,d));}
 }
 visit([],[]);
 for(let q=1;W.length;q++){
   console.log(C,q,W.length);
   const next=[];
   for(const [w,b] of W)for(let g=1;g<=C;g++)for(let h=1;h<=C;h++){
     const v=[g,h,...w];if(!good(v))continue;
     const E=v.reduce(update,[]);
     if(E.join()===b.concat(Array(2*q).fill(1)).join())next.push([v,b]);
   }
   W=next;
 }
}
```
The consecutive-prime check is separate: sieve up to 4,000,000, enumerate each consecutive block with half-gaps ≤C and length ≤5+2(q_max−1), update E, and read its positive optimal prefix plus unit continuation. This does not address the prime-2 leading-one condition.
