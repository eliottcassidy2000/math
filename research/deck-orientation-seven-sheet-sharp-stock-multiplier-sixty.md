# Seven-sheet deck orientation: sharp multipliers 60 and 2520

In the seven-sheet **orientation model**, columns are (1,r) for six-bit relative words r. Stock capacities are integral. A fractionally feasible integral target always packs after scaling target and capacities by **60** if it lies in the integer lattice of the positive-capacity stock. Without that lattice condition the least universal multiplier is **2520**. Both statements are sharp. This extends the [six-sheet multiplier twelve](https://github.com/eliottcassidy2000/math/blob/4ee9d4bf53a53ee7f5dad3111963f3105fec2cd1/research/deck-orientation-six-sheet-sharp-universal-twelve.md) and concerns no new geometric sheets.

## Why 60 suffices without a seven-column census

We use the classical [Williamson binary determinant bounds](https://doi.org/10.1080/00029890.1946.11991722) of 5 and 9 in orders five and six. An affine cube minor with one all-ones row is bounded by the corresponding one-smaller binary determinant: flip coordinate bits to put one selected vertex at zero, then subtract its column from the others.

Choose a fractional vertex of the box section. Extend its non-bound columns to a seven-column cube basis B; all nonbasis values are integral. If D=|det B|, then D≤9. Denominators at most six all divide 60. For D=7,8,9 the only possible point denominators not cleared by 60 are respectively 7,8,9. In each such case the residual target's class has exact order D in Z⁷/BZ⁷, so that quotient is cyclic. Write z=D x_B. The coordinates of z, together with D, have gcd one.

**Every coordinate of z is nonzero modulo D.** If one were zero, the other six columns would annihilate the remaining primitive coefficient vector modulo D. Those six columns are independent, and their first row of ones can be extended by five coordinate rows to an invertible 6×6 submatrix. Its nonzero determinant has absolute value at most 5. Multiplying the congruence by its adjugate would make this determinant annihilate a vector primitive modulo D, forcing divisibility by D, impossible. Consequently every scaled basis value is at least 60/D inside either bound; in particular none was a dummy basis column of capacity zero.

Some nonbasis **stock** column has generator class in the cyclic quotient. Otherwise, since D is a prime power, all stock columns would lie in its unique maximal subgroup, contradicting the existence of the full-order residual class after subtracting integral nonbasis contributions from the stock-lattice target. Move that stock coordinate inward from its scaled bound to cancel the residue of 60 times the residual. The step t can be chosen as:
```
D    t
7    one of 1,…,6
8    4
9    3 or 6
```
For the last two cases the scaled class is respectively in the subgroup of order two or three. All steps fit the scaled stock. By Cramer's rule every coefficient of the correction per unit step has absolute value ≤9/D, since replacing a basis column is another affine cube minor. Therefore the actual correction is at most 54/D, strictly less than the available 60/D. In particular the corrected basis values are both integral and in stock. This argument needs no enumeration of the full six-bit cube bases and handles positive capacities of any size.

## Why the multipliers cannot be smaller

Use the simplex stocks listed below, word numbers in little-endian binary. Give each listed word one copy; for the target take its unique simplex coefficients a/q. All resulting targets are integer and the smallest common denominator is q, so precisely multiples of q pack.

```
q   words                       a
3   0,14,13,11,7                2,1,1,1,1
4   0,30,29,27,23,15            3,1,1,1,1,1
5   0,3,5,14,22,25              1,1,1,2,2,3
7   0,14,23,29,35,36,50         6,5,1,2,4,6,4
8   0,7,26,43,44,50,57          7,3,6,1,5,6,4
9   0,12,27,38,41,53,56         8,8,2,7,4,3,4
```

For q=3,4,5 every word in its simplex has sixth bit zero. Adjoin the six words with sixth bit one whose first five bits are zero or one of the five unit vectors. Together with the original zero word they generate the full ambient integer column lattice. But the original target has sixth relative margin zero, so none of these six words can enter a positive allocation at any scale. Full-stock-lattice universality therefore forces divisibility by lcm(3,4,5)=60.

Without the stock-lattice condition use the simplex stocks alone for q=5,7,8,9. Any universal multiplier is divisible by lcm(5,7,8,9)=2520. Conversely 2520 clears every possible basis determinant ≤9 at a fractional box vertex, without using any lattice hypothesis.

```js
const words=Array.from({length:64},(_,r)=>[1,...Array.from({length:6},(_,i)=>r>>i&1)]);
function det(A){A=A.map(r=>[...r]);let p=1,sg=1;for(let i=0;i<A.length-1;i++){let b=i;while(b<A.length&&!A[b][i])b++;if(b===A.length)return 0;if(b!==i){[A[b],A[i]]=[A[i],A[b]];sg=-sg;}const q=A[i][i];for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++)A[j][k]=(q*A[j][k]-A[j][i]*A[i][k])/p;p=q;}return sg*A.at(-1).at(-1);}
const W=[[3,[0,14,13,11,7],[2,1,1,1,1]],[4,[0,30,29,27,23,15],[3,1,1,1,1,1]],[5,[0,3,5,14,22,25],[1,1,1,2,2,3]],[7,[0,14,23,29,35,36,50],[6,5,1,2,4,6,4]],[8,[0,7,26,43,44,50,57],[7,3,6,1,5,6,4]],[9,[0,12,27,38,41,53,56],[8,8,2,7,4,3,4]]];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(const [q,I,a] of W){
 const B=I.map(i=>words[i]);
 const b=B[0].map((_,j)=>B.reduce((s,v,i)=>s+a[i]*v[j],0)/q);
 if(a.some(v=>v<0||v>q)||a.reduce(gcd,q)!==1||b.some(v=>v%1))throw Error([q,b]);
 const cols=[0,...Array.from({length:6},(_,i)=>i+1).filter(j=>B.some(v=>v[j]))];
 if(cols.length!==B.length||Math.abs(det(B.map(v=>cols.map(j=>v[j]))))!==q)throw Error(I);
}
```
