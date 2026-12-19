# The first masked-neighbor mismatch is exactly the first left-row mismatch

For a Rule 30 orbit write c(t)=u_t(0) and m(t)=(1+c(t))u_t(1), over F₂. The [masked-neighbor decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/550701d6703171fe11dd10df1cb0f21375eafa2f/abstract-concepts/rule30-masked-neighbor-and-stationary-run-deadlines.md) can be strengthened from a sufficient readout to an exact prefix correspondence.

**Prefix isometry.** Compare two windows (possibly from different orbits) in which the first L+1 center bits agree. Their L masked-neighbor bits agree through offset d−1 if and only if the left row at their two starting times agrees through depth d, for every 0≤d≤L. If the first masked difference is at zero-based offset k<L, the *nearest* differing left cell in the two start rows is at depth exactly k+1, not simply somewhere within that depth.

## Antidiagonal proof

For a center prefix fixed in advance, u_(a+t)(−j) depends only on masked offsets through t+j−1, and its dependence on that last bit is XOR with coefficient one. At j=1 this is the rule identity u_(a+t)(−1)=c(a+t+1)+c(a+t)+m(a+t). For the induction, solving the local rule for the cell at −(j+1) uses the output at (a+t+1,−j) XOR the OR of the two current cells at −j and −(j−1). The output term has last masked bit t+j with coefficient one. Both OR inputs depend only on earlier bits. Thus the reversed wedge is a triangular bijection when all mask bits are formally free, and it restricts to a prefix isometry even on the masks realized by this rule (which are forced zero at center-one times). No forward realization of an arbitrary masked trajectory is claimed.

## A shorter deadline on the actual singleton

Compare starting times a and a+h. At b=a+h write l_b(j)=u_b(−b+j), and let J be the largest j<h with l_b(j)=1. It exists because l_b(0)=1. At depth b−J the first row is outside its support, while the later row has a one. Therefore if center bits match through offset b−J, the first retained right-bit difference occurs by offset b−J−1, at absolute time 2a+h−J−1. This uses the last occupied point *before* the old left edge, not necessarily the outermost occupied point of the later row.

For b≥1,026,590 and 1≤h≤200,000 the [verified moving-left clock](https://github.com/eliottcassidy2000/abstract-structures/blob/03e944e1e2463e13d3816fc8f339f399f6e46786/abstract-concepts/rule30-six-clock-splits-and-periodic-run-obstruction.md) has no 24-cell zero run in its first 200,000 positions. If h≥24 use the last 24 positions below h; if h<24 use l_b(0)=1. Either way h−J≤24. Thus any allegedly eventual center period p forces a mask mismatch by **2a+23** for every positive multiple h≤200,000 of p and every sufficiently late a. This is a conditional finite range in h. It does not give a bound uniform over unbounded shifts, next-neighbor regularity, or a proof of the prize.

## Replay

24,672 actual pairs check the rim witness, and 12,231 prefix comparisons extend the common-center part by one bit at a time. The last output counts tested prefixes already containing a mismatch.

```js
const O=700n,R=[1n<<O],bit=(row,x)=>Number((row>>(O+BigInt(x)))&1n);
for(let t=0;t<600;t++)R.push((R[t]<<1n)^(R[t]|(R[t]>>1n)));
const C=R.map(row=>bit(row,0)),M=R.map(row=>(1^bit(row,0))&bit(row,1));
let pairs=0, comparisons=0, contradictions=0;
for(let a=0;a<=256;a++)for(let h=1;h<=96;h++){
 const b=a+h;let j=h-1;
 while(!bit(R[b],-b+j))j--;
 const D=b-j;
 if(bit(R[a],-D)===bit(R[b],-D))throw Error(["rim",a,h,j]);
 let k=0,leftSame=true,maskSame=true;
 while(a+h+k+1<R.length&&C[a+k]===C[b+k]&&C[a+k+1]===C[b+k+1]&&k<D){
  leftSame&&=bit(R[a],-k-1)===bit(R[b],-k-1);
  maskSame&&=M[a+k]===M[b+k];
  if(leftSame!==maskSame)throw Error(["prefix mismatch",a,h,k]);
  if(!maskSame)contradictions++;
  comparisons++;k++;
 }
 pairs++;
}
console.log(pairs,comparisons,contradictions);
```
