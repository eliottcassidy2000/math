# Four deletion views give the sharp all-subset Gilbreath threshold

This sharpens [Kaczynski's logarithmic-slack bound](https://github.com/eliottcassidy2000/math/commit/8666861efb2896176180489fe90dcf709011d31f), following [Euclid's distinction between reading a realized prime patch and forcing a mask on unknown subsets](https://github.com/eliottcassidy2000/abstract-structures/blob/e9510ef7a04afadcadca306b384ef0eec304f2b8/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md).

**Theorem.** Let m≥3 and x_0<...<x_m be real. Take the winner triangle (L/R/tie at each absolute-gap comparison, starting just after the ordinary gap row) after deleting each of the points at indices 0, 1, m−1, m. If these four marked triangles agree, their common triangle is strictly all-L or strictly all-R. In particular the universal m-subset theorem holds at pool size m+1, and this threshold is sharp.

**Proof.** Compare the windows obtained by deleting the first and last points. At every comparison order, the suffix of one winner row is the prefix of the other: the same source interval is merely shifted by one position. Equality of the two masks therefore makes each row constant. The first comparison row cannot be tie: in its rightmost cell, relative to deleting x_m, deleting x_(m−1) replaces the last source point x_(m−1) by x_m, strictly enlarging the right gap while leaving the left gap fixed. If the first comparison row is L, reflect and negate the inputs, swapping L/R and the two interior deletions. It suffices to handle R.

Write Δ for the signed forward difference. Suppose d≥3 is the first comparison order (numbering ordinary gaps as order 1) not all-R. Every absolute row before order d equals its signed forward-difference row, in each of the four views. In the view deleting x_m, look at the rightmost order-d cell. Its signed comparison is the difference of two positive order-(d−1) parents. Its left parent is at most the rightmost first-order gap of its own source interval: strip one order at a time via Δ^r x_i=Δ^(r−1) x_(i+1)−Δ^(r−1) x_i, with the subtracted term positive. In particular the left parent is at most B=x_(m−1)−x_(m−2), the last gap of the view. Therefore the signed comparison is ≥−B.

Now delete x_(m−1) instead of x_m. The same rightmost order-d cell has the same list of sources except the terminal entry is replaced by x_m. It is still a signed order-d comparison since all earlier rows agree and are R. The coefficient of the terminal source in Δ^d is exactly +1, so its signed comparison increases by G=x_m−x_(m−1). The first comparison row in the right-shifted window says G>B. The resulting cell is strictly R, contradiction. This proves the theorem.

If all m-subsets of a larger pool agree, restrict to any m+1 points. At size m there is only one view; an arithmetic progression has ties, and for m≥4 starting with gaps 1,3,2 already gives a mixed mask. Thus m+1 is the sharp pool-size threshold. The proof gives four fixed views, not a claim that four is the minimum number of views.

**Dictionary and scope.** Deleting the two ends gives a registration identity: the same cone retains its full value and comparison label under a positional shift. Deleting the penultimate point then uses a unit terminal coefficient, a signed analogue of a marked boundary read. Unlike a modulo-2 read, it uses real order and the sign of the perturbation. This is an obstruction to forcing a common mask without knowing which subset survives. It is not a restriction on mixed patches that may actually occur among consecutive primes, nor a Gilbreath wall-persistence theorem.

**Replay.** Exhaustive positive integer gaps 1..5, at m=3..8: 488,250 pools, six agreeing four-view masks, all homogeneous. The exact real proof does not depend on the replay.

```js
function mask(pool,j) {
  const x=pool.filter((_,i)=>i!==j);
  let a=x.slice(1).map((y,i)=>y-x[i]), w="";
  while(a.length>1) {
    const d=a.slice(1).map((y,i)=>y-a[i]);
    w+=d.map(z=>z>0?"R":z<0?"L":"=").join("");
    a=d.map(Math.abs);
  }
  return w;
}
let checked=0, shared=0;
for(let m=3;m<=8;m++) {
  for(let k=0;k<5**m;k++){
    let v=k, p=[0];
    for(let i=0;i<m;i++){p.push(p[i]+1+v%5);v=Math.floor(v/5);}
    checked++;
    const w=mask(p,0);
    if(w!==mask(p,m)||w!==mask(p,m-1)||w!==mask(p,1))continue;
    shared++;
    if(!/^R+$|^L+$/.test(w))throw Error(String(p));
  }
}
console.log({checked,shared});
```
