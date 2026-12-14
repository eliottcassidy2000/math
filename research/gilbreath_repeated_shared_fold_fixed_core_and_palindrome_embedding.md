# The recurrent fold core can be read by two binary searches

[Repeated-block finite stopping test](https://github.com/eliottcassidy2000/math/commit/9620ed314f7e363bd33fe9602693bd93f4463b87) · [Charge and sorting reset](https://github.com/eliottcassidy2000/abstract-structures/commit/68d3aa20da2ceb4329323fbdf82e0caf42173752) · [Atlas: capped matched suffix](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-capped-driver-matched-suffix-reset.md).

Let f be the return map of an arbitrary nonzero block W of s shared integer drivers, and C its largest driver. Define g=f². On the whole integer range [0,C], the recurrent states of f form one ordinary interval [A,B] of integers, not separate unrelated parity cores. They are exactly the zeros of g(x)−x. As in the [parallel fixed-point search](https://github.com/eliottcassidy2000/math/commit/5e2f555f013247526084496c25fa25592580e2c9), both endpoints can be found in O(s log(C+1)) elementary folds by binary search, without iterating forward to equilibrium. On that interval f is either identity or reflection. Both statements concern the prescribed shared drivers; the final construction puts any specified number of repeats into a single nonnegative difference triangle.

## Global core and exact gap read

Every fold is nonexpansive, and [0,C] is invariant. Any periodic orbit of a nonexpansive map on a real line is an isometry on that finite orbit: successive distances cannot decrease around a full cycle, so are equal. Such a finite-set isometry is identity or reflection and has order at most two. It follows that the eventual image of [0,C] on the integer grid is exactly Fix(g). Also h(x)=g(x)−x is nonincreasing, because g(y)−g(x)≤y−x for x≤y. Thus the fixed set is an interval, and the first h≤0 and last h≥0 are its endpoints (existence follows from the finite invariant set). Fixed endpoints force all intervening heights to be fixed as well. Every periodic state outside [0,C] is impossible: above C a full block either enters the invariant range or decreases by the positive sum of all its drivers. If all drivers are zero the return is the identity without a finite cap.

Intersect [A,B] with the desired entrance parity for the largest permanent spread on that parity. Any pair in this core keeps its full distance at *every individual fold*, because it returns after two blocks and no intermediate fold can increase distance. Conversely all integer trajectories eventually reach the core; an arbitrary entrance interval may reach only a subset of it. If a block has odd total charge then it flips parity, so its core is a reflection with A+B odd, and its two parity fibers have equal size. To evaluate an actual entrance interval, propagate the parity endpoints until its image is inside the core. This takes at most C+1 double blocks after it lies inside [0,C], because the images of the full same-parity interval under g are nested; until stabilization at its fixed points they lose at least one point at each double block. Thereafter its spread is exact and constant.

For a block (a,b) with a+b>0, the core is [a,b] if a<b, [0,a] if a=b, and [0,a−b] if a>b. For equal drivers the double fold fixes exactly [0,a]. In the first case f(x)=x+b−a for x≤a and f reflects [a,b]. In the second, on the invariant range [0,a] the map is x↦|x−(a−b)|, which walks downward until reaching the reflecting interval. This includes the adjacent-pair one-state-per-parity cases without replacing their separate exact reset times.

## Realize any long transient block as a physical common run

In fact any chosen finite nonnegative word w₀,…,w_(t−1) can be the **first** t common drivers of a nonnegative palindrome row of length 2t−1. First construct a left half of length t with those left-driver values: start with row (w_(t−1)), and work upward, prepending the prescribed left endpoint and taking all increments equal to the entries of the lower row, with positive signs. Each predecessor is nonnegative and takes precisely the required absolute differences. Now reflect that half around its last cell. Every difference row is a palindrome, so the two endpoint drivers agree everywhere. Its first t left-driver readings still depend only on the original half. The length 2t−1 is sharp in the worst case, even if the lift need not be palindromic. For t≥2 prescribe w=(a,0,…,0,1) with a>0. A left edge beginning with a and then t−2 zero readings forces its first t−1 row entries all equal to a: inductively, as long as the known prefix is constant, the next left reading is just the absolute difference between the next entry and a. A common right edge forces the last t−1 entries all equal to a too. At length at most 2t−2 these regions cover the row, so the final required positive driver cannot occur. The construction at length 2t−1 uses a positive row when a>0. Taking w to consist of any number of copies of (2,5), for instance, puts permanent-gap behavior into an arbitrarily long common *initial* driver run of a physical triangle. The unprescribed bottom may subsequently merge the pair. There is no claim of a prescribed infinite tail in one prime difference array, or of consecutive-prime realization.

Replay: 19,524 nonzero words through length six on drivers 0,…,4; 39,048 exact parity-core comparisons.
```js
let words=0,cases=0;
for(let n=1;n<=6;n++)for(let z=0;z<5**n;z++){
 const W=Array.from({length:n},(_,j)=>Math.floor(z/5**j)%5), C=Math.max(...W);
 if(!C)continue;
 const f=x=>W.reduce((t,e)=>Math.abs(t-e),x),g=x=>f(f(x));
 const core=Array.from({length:C+1},(_,i)=>i).filter(x=>g(x)===x);
 const lo=core[0],hi=core.at(-1);
 if(core.length!==hi-lo+1)throw Error('not interval');
 if(core.some(x=>f(x)!==x)&&core.some(x=>f(x)!==lo+hi-x))throw Error('not isometry');
 for(let p=0;p<2;p++){
  let S=Array.from({length:Math.floor((C-p)/2)+1},(_,i)=>p+2*i);
  const E=S.filter(x=>g(x)===x);
  for(let t=0;t<=C;t++)S=[...new Set(S.map(g))].sort((a,b)=>a-b);
  if(S.join(',')!==E.join(','))throw Error('wrong recurrent set');
  cases++;
 }
 words++;
}
console.log(words,cases);
```
