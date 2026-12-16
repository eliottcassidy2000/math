# Seven- and eight-pair crowns: sharp robust prime budgets

In the [disjoint-tile crown compiler](https://github.com/eliottcassidy2000/math/blob/e1bdf9179107565489623245474e8de37bc7623a/research/gilbreath-crown-compiler-sharp-robust-prime-budgets.md), require d distinct prime witnesses for every forbidden directed cross pair of a crown with m matched pairs. The exact budgets are
```
m=7: 5 at d=1; ceil(7d/2) for d≥2.
m=8: 5 at d=1; ceil(7d/2)+1 if d≡2 mod 4; ceil(7d/2) otherwise.
```
This extends the [five- and six-pair constructions](https://github.com/eliottcassidy2000/math/blob/d3c43c945254f29991e34b6533b7d18a3b3c9b01/research/gilbreath-crown-five-six-robust-fano-and-hemi-icosahedron.md). It is an exact compiler budget, not an optimization over general wheel layouts.

## Lower bounds and the eight-pair obstruction when d≡2 mod 4

A cut covers at most floor(m²/4) directed pairs, giving ceil(7d/2) at either size. At d=1 the word family must be an antichain; four coordinates have maximum width six, whereas five coordinates have ten distinct 2-subsets.

With eight indices and d≡2 mod 4, the counting bound 7d/2 is an odd integer. Equality would make every cut balanced and every ordered pair separated exactly d times. For any two binary row words, the difference between the two directed separation counts is the difference of their weights. All row weights would therefore agree. But with an odd number of balanced cuts their mean weight is a half-integer. Thus one extra cut is necessary. At d=2, eight cuts suffice by using any eight distinct nonconstant affine Boolean functions on F₂³ as **row words** of length eight. Each has weight four and distinct words have Hamming distance four or eight, hence at least two directed separations in each direction.

## Finite banks and all d

For seven indices, d=2 uses the seven Fano lines as rows. For either size, d=3 uses these eleven cuts on eight indices, encoded as bit masks:
```
90,61,214,51,108,180,143,217,71,170,225
```
For eight indices at d=4, use as cut columns all fourteen nonconstant affine Boolean functions on F₂³. For each pair of vertices, the four linear functionals nonzero on their difference each give one ordered separation when their two affine translates are used. For d=5 use these eighteen cuts:
```
195,11,23,110,93,225,180,113,114,172,58,76,150,153,198,37,171,216
```
The following checks the two explicit banks entirely in integers.
```js
const T=[
 [3,[90,61,214,51,108,180,143,217,71,170,225]],
 [5,[195,11,23,110,93,225,180,113,114,172,58,76,150,153,198,37,171,216]]
];
for(const [d,L] of T)for(let x=0;x<8;x++)for(let y=0;y<8;y++)if(x!==y){
 if(L.filter(a=>(a>>x&1)&&!(a>>y&1)).length<d)throw Error([d,x,y]);
}
```
At seven indices concatenate the d=2 bank as often as needed, with one d=3 bank when the target is odd. At eight indices use repetitions of the d=4 bank and one bank for d=2, 3, or 5 as required by the remainder modulo four. The even d≡2 case always pays exactly one extra cut; both odd classes reach the counting bound. The first version of this note erroneously counted two eleven-cut d=3 banks as 21 cuts at d=6; they use 22 and the parity argument proves that is optimal. The d=3 and d=5 solutions need not be complement-paired; the equal-weight obstruction is exactly what makes the independent directed cuts useful.
