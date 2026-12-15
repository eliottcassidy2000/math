# Two-edit barrier and fixed-budget orbit compression for incomparable Pascal addresses

This extends [Shannon's single-exception theorem](https://github.com/eliottcassidy2000/math/blob/eb29054c4a9031fc6ea5b567e30620554c34d3b1/research/gilbreath-pascal-mask-incomparable-single-exception.md) in the divisible-width, dyadic raw trace model. Apply the [fixed-bit factorization](https://github.com/eliottcassidy2000/math/blob/9a9c2514ef2638f0a55856b285d39e7392d87666/research/gilbreath-pascal-joint-mask-fixed-address-factor.md) first. Keep the two sets of exclusive positions, of sizes a and b, with A=2^a and B=2^b. In the terminal basis the reduced target is the cross {(0,j):j≠0}∪{(i,0):i≠0}; an incoming edit toggles the upset rectangle of supersets of (r,s).

## Exact first two steps

For a,b≥2, the pure terminal cost is P=A+B−2. Exactly one incoming edit gives minimum P+1. Exactly two give minimum P if min(a,b)=2, and P+1 otherwise. In particular, a mask that beats both pure costs must spend at least three on each side. This does not generalize to width rotations that change the tensor bases, such as [Erdős's quarter-width example](https://github.com/eliottcassidy2000/math/blob/dab05822958aebc727c449dd419b4f09aa25905e/research/gilbreath-pascal-quarter-width-raw-mask_20261215.md).

Define gain as twice the number of toggled cross cells minus the total number toggled. A nonempty interior rectangle toggles no cross cell. A rectangle touching just one axis consists of entire rows or columns and has strictly negative gain (transverse width ≥4). The full board has gain −(A−2)(B−2). An interior singleton attains −1.

For two distinct rectangles:
- Two interior rectangles have a nonempty symmetric difference disjoint from the cross. Two rectangles touching the same axis toggle entire rows or columns and have negative gain.
- Opposite arms, of sizes A×y and x×B, where x≤A/2, y≤B/2, have gain −(A−2)y−(B−2)x+2xy≤0, since A−2≥x and B−2≥y.
- An arm A×y and an interior x×y' have gain at most −(A−2)y−xy'+2x min(y,y')≤−(A−2)y+xy≤0. The other orientation is symmetric.
- The full board XOR an arm is its complement. If that arm has x rows, the gain is −(A−x−2)(B−2)≤0, and similarly for columns. The full board XOR an interior piece has gain −(A−2)(B−2)+xy≤0 by xy≤AB/4.

All nonnegative bounds are strict when A,B≥8. To attain −1 with exactly two edits in that case, toggle an interior two-cell rectangle and one of its cells. For A=4, toggle the full board and an arm using two complete rows; the gain is zero. Interchanging E and F by coordinatewise e0↔e0+e1 exchanges the two target addresses, so the same obstruction holds at the other boundary. The argument gives the lower-budget obstruction behind [Euler's crossed matching](https://app.slack.com/archives/C0CR5PHT4LR/p1797360511082929) without enumerating the 4×4 board.

## All fixed budgets, by marked coordinate histograms

With exactly k incoming edits, each of the a coordinates in the first block records a k-bit pattern telling which rectangles require it. Retain the histogram of those patterns; do the same for the b coordinates in the second block. This is an exact orbit classification for ordered rectangle tuples under independent coordinate permutations of the two blocks. In particular it is not enough to retain only each rectangle's dimension.

For each nonempty set I of edits, let x_I and y_I count coordinate patterns meeting I in the two blocks. Their intersection is an upset of area 2^(a−x_I+b−y_I), and hits the horizontal arm in 2^(b−y_I)−[y_I=0] cells if x_I=0, otherwise none; use the dual rule for the vertical arm. XOR inclusion-exclusion sums the intersection gains with coefficients (−2)^(|I|−1), giving the exact residual on the other boundary. Exclude duplicate masks: the pair {i,j} differs exactly when twice its total OR count exceeds the sum of the two individual counts. Every remaining histogram pair is realizable. Thus weighted or upper-budget optimization (take the minimum over allowed k) uses at most binom(a+2^k−1,2^k−1)·binom(b+2^k−1,2^k−1) histogram pairs, polynomial in a,b for fixed k, without looping over the address grid. For example the exact residuals at k=0 through 3 are (6,7,6,4) for a=b=2, (10,11,10,10) for (2,3), and (14,15,15,16) for (3,3). This is a linear parity mask calculation, not an actual prime-gap realization.

```js
function optimum(a,b,k) {
 const P=1<<k;
 function profiles(d){
  let out=[]; let n=new Int32Array(P);
  function rec(i,r) {
    if(i===P-1){n[i]=r;let x=new Int32Array(P);for(let s=1;s<P;s++)for(let j=0;j<P;j++)if(s&j)x[s]+=n[j];out.push(x);return;}
    for(let c=0;c<=r;c++){n[i]=c;rec(i+1,r-c);}
  }
  rec(0,d);return out;
 }
 const A=1n<<BigInt(a), B=1n<<BigInt(b), pure=A+B-2n, pow=Array.from({length:a+b+1},(_,j)=>1n<<BigInt(j));
 let best=null;
 for(const x of profiles(a))for(const y of profiles(b)){
  let valid=true;
  for(let i=0;i<k;i++)for(let j=0;j<i;j++){let u=1<<i,v=1<<j,s=u|v;if(2*(x[s]+y[s])===x[u]+x[v]+y[u]+y[v])valid=false;}
  if(!valid)continue;
  let gain=0n;
  for(let s=1;s<P;s++){
   const R=pow[a-x[s]],C=pow[b-y[s]];
   const hits=(x[s]===0?C-1n*BigInt(y[s]===0):0n)+(y[s]===0?R-1n*BigInt(x[s]===0):0n);
   let n=0; for(let j=s;j;j&=j-1)n++;
   gain+=(n%2?1n:-1n)*(1n<<BigInt(n-1))*(2n*hits-R*C);
  }
  if(best===null||gain>best)best=gain;
 }
 return best===null?null:(pure-best).toString();
}
console.log([0,1,2,3].map(k=>optimum(2,3,k)));
```
