# Three adaptive reads can win beyond the tree fork law

Euler's [three-read substitution theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) assumes independent symmetric edge channels on a tree. Even *all* pairwise marginals and equal positive root-to-leaf correlations cannot replace the fork law.

Take a uniformly random sign board with first row `X,Y` and second row `Z,W`. Give the root sign R one of two conditional means:

    m0 = (X+Y+Z+W)/8
    m1 = (X+Y+Z+W+3XY(Z-W))/8.

These define probability laws: for m1 the numerator has absolute value at most 4 when Z=W, and at most 8 otherwise. Both laws have global sign-flip symmetry. All four observations are jointly uniform in both (not merely pairwise independent), and E[R·V]=1/8 for each named observation V in both. Hence all two-variable marginals, including those with R, agree. The only posterior coefficients changed are the named cubic terms XYZ and XYW, with opposite signs.

For a set of reads T, the Bayes accuracy is (1+E|E[R|T]|)/2. For m1 the fixed triples that contain X,Y each have accuracy 11/16: the sum of the eight absolute projected posterior numerators is 24. The other two triples have accuracy 19/32 because both cubic terms average to zero. A fixed bank of fewer reads can only do worse. In contrast, read X,Y, then choose Z on agreement and W on disagreement. The projected posterior mean is (X+Y+4Z)/8 on the first branch and (X+Y+4W)/8 on the second. The chosen sign dominates in both cases, giving 3/4, a gain of 1/16 over the best fixed bank. All four signs give the same 3/4 accuracy: on Z=W the average absolute numerator is 2, and on Z=-W it is 6. In the control m0, any adaptive three-read transcript has three independent fair signs and projected posterior equal to one eighth of their sum, so its accuracy stays 19/32.

Three reads and four available observations are minimal for this kind of gap under global sign-flip symmetry. With only two reads, the optimal second index after the first + sign is also an optimal index after the first − sign, by sign symmetry, so a fixed pair suffices. With at most three available observations the fixed bank can read them all.

## Matrix interpretation

The row-product XY is a parity seam: it specifies which lower cell carries the additional signal. Forgetting that seam but retaining the entire unmarked board distribution and each root-edge correlation does not preserve the feedback budget. This is a statistical counterexample on a marked binary board, not a failure inside the tree model or a claim about unmarked tournament isomorphism classes.

## Exact replay

```js
const signs=[-1,1], rows=Array.from({length:16},(_,i)=>signs.map((_,j)=>j).concat([2,3]).map(j=>((i>>j)&1)?1:-1));
function check(b) {
  const W=rows.map(([x,y,z,w])=>x+y+z+w+b*x*y*(z-w));
  if(W.some(v=>Math.abs(v)>8)) throw Error("not a posterior");
  function score(read) {
    const cells=new Map();
    for(let i=0;i<16;i++){const k=read(rows[i]).join(",");cells.set(k,(cells.get(k)??0)+W[i]);}
    return 64+[...cells.values()].reduce((s,x)=>s+Math.abs(x),0)/2; // accuracy times 128
  }
  const fixed=[0,1,2,3].map(j=>score(r=>r.filter((_,i)=>i!==j)));
  const feedback=score(([x,y,z,w])=>[x,y,x===y?z:w]);
  const full=score(r=>r);
  return {fixed,feedback,full};
}
const marked=check(3), control=check(0);
if(JSON.stringify(marked)!=='{"fixed":[76,76,88,88],"feedback":96,"full":96}' ||
   JSON.stringify(control)!=='{"fixed":[76,76,76,76],"feedback":76,"full":76}') throw Error(JSON.stringify({marked,control}));
```
