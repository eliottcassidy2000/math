# Generic Ferrers charts need exactly five extra checks against two lies

For the untied [60-chart Mondrian Ferrers atlas](https://github.com/eliottcassidy2000/math/blob/27240133a6600790e8d06e10fd77875122d0194b/research/mondrian-24-ferrers-contact-atlas-and-binary-read-budgets.md), protect all physical contact reports by extra independent pooled checks. The sharp number for **two wrong reports is five**, even allowing nonlinear checks. The earlier [mixed-fault note](https://github.com/eliottcassidy2000/math/blob/f2f6241e42cf95b2089f0a4c860a4320c652cd3a/research/mondrian-ferrers-outer-mixed-fault-sharp-and-two-lie-bounds.md) leaves the *tied* atlas at eight to nine linear checks; the new result is the different, generic regime.

More generally, for a generic 2×m Ferrers seam with h independent binary height switches, define c_m=2 for m=1, 3 for m=2, and 4 for m≥3. The exact minimum added length r is the least integer with
```
2^r − 1 − r − binom(r,2) ≥ c_m + h.
```
Every height switch here changes its two own disjoint physical contacts.

## Lower bound: one chart and its nearest neighbors

A generic path can have c_m turns at distinct antidiagonals. A unit flip at each turn changes two physical reports. The h height switches give h further neighbors at the same physical distance two. Any two of these neighbors have physical distance at most four, so their appended reports must be distinct; moreover each appended word must differ from the central appended word in at least three positions. There are exactly 2^r−1−r−binom(r,2) such words. This argument does not assume linearity.

## Upper bound: which two flips have to use different check words

View the path as a Ferrers order ideal. Give each cell a binary check column of weight at least three. Give each switch its own such column. Output the XOR of columns of the selected cells and switches. In a generic path every antidiagonal contains exactly one occupied contact: a cell membership is just the XOR of the contacts beyond its threshold on that antidiagonal. Therefore this construction is linear in the physical contact reports.

Two different generic paths disagree on exactly two physical contacts per changed antidiagonal. If exactly one antidiagonal differs, the Ferrers ideals differ by one cell. If exactly two differ, each differing ordinate is only one apart: for consecutive differing antidiagonals this follows by looking at the common antidiagonal before the first and after the second; for separated ones it follows at each isolated change. Thus the ideal difference has exactly two cells. They are incomparable (one may change either way) or a covering pair in the product order (if comparable, every intermediate cell would have to change too).

Color cells so adjacent cells or incomparable cells have different colors. In a 2×m board, two alternating colors in each row, disjoint between rows, suffice. At m=2 three colors suffice because the conflict graph is K4 minus one edge; at m=1 the two cells just need two colors. Use separate colors for all h switches. A two-contact physical difference now gains at least three check bits, and a four-contact difference gains at least one, since the two changed colors are distinct. Every other nonzero physical distance is already ≥6. This matches the lower bound in all cases.

For the original m=4,h=2 generic atlas, one sufficient bank in the physical coordinate ordering of the earlier note has check columns
```
11 0 0 7 6 0 11 9 0 7 13 0 0 19 0 21 0
```
with minimum extended distance exactly five. Ties are not allowed: a diagonal tie changes physical parity and invalidates the even-distance reduction.

```js
console.log((()=>{
const W=[];function walk(i,j,m){m|=1<<(3*i+j);if(i===4&&j===2){W.push((m&~(1|1<<14))>>1);return;}if(i<4)walk(i+1,j,m);if(j<2)walk(i,j+1,m);}walk(0,0,0);
const A=W.flatMap(w=>[1,2].flatMap(x=>[1,2].map(y=>w|(x<<13)|(y<<15))));
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const C=[0,1,0,1,2,3,2,0],tag=[7,11,13,14,19,21],B=Array(17).fill(0);
for(let i=0;i<4;i++)for(let j=0;j<2;j++){
 for(let a=0;a<=4;a++)for(let b=0;b<=2;b++)if(a+b===i+j+1&&b>j)B[3*a+b-1]^=tag[C[j*4+3-i]];
}
B[13]=tag[4];B[15]=tag[5];
let min=100;
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
 let z=A[i]^A[j],r=B.reduce((s,b,k)=>s^(z>>k&1?b:0),0);
 min=Math.min(min,pop(z)+pop(r));
 if(pop(z)+pop(r)<5)throw Error([i,j,z,pop(z),pop(r)]);
}
return {B,min,n:A.length};
})());
```
