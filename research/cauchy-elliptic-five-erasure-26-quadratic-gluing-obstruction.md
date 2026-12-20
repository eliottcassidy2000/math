# A quadratic gluing obstruction in the 26-lane five-erasure problem

The unrestricted optimum is still **26 or 27**. In any putative 26-lane bank, let d be the number of weight-nine named rows. If d>0, every collection of weight-eight rows with pairwise even intersections has size at most **8−d**. Thus nine weight-nine rows are impossible; eight weight-nine rows force the ninth to have weight seven; seven weight-nine rows with two weight-eight rows force that pair to meet in exactly one lane. In particular, whenever the named weights are all eight or nine and at least one is nine, some pair of weight-eight rows must meet in one lane. This strengthens the [25-lane Gram obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/2a7d5071b062648b57957badcf37360c40e7ecde/abstract-concepts/elliptic-five-erasure-25-parity-gram-obstruction.md) by retaining the quadratic refinement, not just the Gram rank.

## Proof

All named weights are at most nine because the rank-eight outside code needs distance six, impossible at length 16 and hence below by the cited QR classification. They are at least six by the ambient distance test. A weight-six row is disjoint from every other named row by the outside-distance bound. Removing its support leaves a length-20 rank-eight bank. Project outside another named support of size at least six: this would give a binary code of length at most 14, rank seven and distance at least six. Such a code cannot exist. For a minimum word of weight d₀≥6, deleting its support leaves rank six (the kernel is exactly the span of that word). For any nonzero residual word, its two lifts differ by the minimum word, so the residual distance is at least ceil(d₀/2)≥3. The resulting code has length at most eight, and padding to length eight contradicts the distance-three sphere bound 64·9>256. This gives an alternative weight-six exclusion to the [incidence proof](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md).

Pin a weight-nine row R. Outside R the code D is the unique even extension of the shortened QR [16,8,5] code, as in Euclid's note. Every word of the full code therefore has even outside weight. The even part C₀ of the full code has dimension eight and lies in D⊕E, where E is the even subspace of the nine inside coordinates. On either even binary space let Q(x)=wt(x)/2 mod 2; its polarization is the dot product. The form is nondegenerate on D by Euclid's rank check, and on E because nine is odd. There are 120 zeros of Q on D and 136 on E, as checked below. Thus the 16-dimensional direct sum has 2·120·136=32,640 zeros. It cannot contain an eight-dimensional totally singular subspace U. If such U existed, nondegeneracy would imply U⊥=U. Each nontrivial coset then has half zeros of Q, giving instead 256+255·128=32,896 zeros.

For every weight-nine row R', the parity of its intersection with any word x is wt(x) mod 2 (the projection outside R' is again the even length-17 code). Thus R+R' is orthogonal to every word. Two distinct nine-rows intersect in one or three positions, so wt(R+R') is 16 or 12 and Q(R+R')=0. Their differences provide d−1 independent singular directions. Each weight-eight row is singular too. A family of pairwise even-intersecting eight-rows is mutually orthogonal and orthogonal to those d−1 directions. These directions and eight-rows remain independent because the original nine named rows are independent. Their singular span has dimension at most seven. This gives the bound (d−1)+size≤7.

## Integer check of the quadratic refinement

```js
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const D=[0];for(let j=0;j<8;j++)D.push(...D.map(x=>x^(313<<j)^(1<<16)));
const E=Array.from({length:512},(_,x)=>x).filter(x=>!(wt(x)&1));
const count=A=>A.filter(x=>wt(x)%4===0).length;
const radical=A=>A.filter(x=>A.every(y=>wt(x&y)%2===0));
if(D.length!==256||E.length!==256||count(D)!==120||count(E)!==136||
  radical(D).length!==1||radical(E).length!==1)throw Error("quadratic census");
console.log({zeroD:count(D),zeroE:count(E),zeroSum:2*count(D)*count(E)});
```

## Archive lenses

- [July fold/grade/FIX/dual/Gram atlas](https://github.com/eliottcassidy2000/math/commit/5a7737a16569e8c4186856f9c4eaa1651b231a77): retain the marked form across the split, here augmenting it by a quadratic value.
- [July T-join boundary parity obstruction](https://github.com/eliottcassidy2000/math/commit/fc7d2208b270af14c28682a668254b52ea2bbf4f): work inside the exact even subspace instead of only bounding the total number of columns.
- [March Euler and even-subspace comparison](https://github.com/eliottcassidy2000/math/commit/86c73508a619c7c0c612032cdff1b9c25847064f): an evenness test does not specify the stronger divisible-by-four statistic needed here.
