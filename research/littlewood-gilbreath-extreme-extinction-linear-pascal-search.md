# Find the exact Gilbreath extreme-height handoff in linear time

The [extreme-run Pascal method](https://github.com/eliottcassidy2000/math/blob/09c7a33f910fa21e00d4c6af5535c2b9f2faf5c3/research/riemann-gilbreath-cap-two-handoff-by-extreme-run-pascal-transform.md) computes every Pascal coefficient in O(N log N). The handoff only needs the *last* nonzero coefficient of each run. That can be found in O(N) time, with at most ℓ−1 XORs on a run of length ℓ and no extra storage beyond a mutable tape of its bits. The same decoder works at any integer cap M>0, as in the [maximum-height rule](https://github.com/eliottcassidy2000/math/blob/1e3be3026ed599767c38558c6cf4adbc8b04086d/research/gilbreath-cap-four-reset-flip-and-extreme-extinction.md).

## Why search only one branch

For a length-ℓ bit tape a, its left-wall XOR values are c_t=⊕_(j⊆t) a_j, with the sum over binary submasks. This follows by expanding (1+x)^t in characteristic two. Let H be the largest power of two strictly less than ℓ, and let m=ℓ−H. The lower H entries of c are the transform of a[0:H]. The upper m entries, at times H+t, are the transform of the m-bit tape b_j=a_j XOR a_(H+j). Indeed a submask of H+t either has the high bit H or does not. This upper block is all zero iff b is all zero, because the order-triangular Pascal map is invertible (unit diagonal).

- If b is nonzero, the last nonzero output lies in this upper block: add H to the answer and search b.
- If b is zero, discard it and search the unchanged lower block.

Store b in the upper input cells. Each step uses m XORs and discards at least m cells, so the work telescopes. In particular a non-power-of-two tail is never treated as a padded extension. Equality at the split is the decision; computing the rest of the Pascal transform is unnecessary.

## Return to nonnegative heights

A height M in row d can only come from an input window entirely in {0,M}. For d=1 this is immediate; inductively the first difference row must be all 0 or M and contain M somewhere to have apex M. Its edge with difference M fixes the two original endpoints as extremes, and adjacent edges of difference zero propagate equality until the next extreme edge. Conversely, within such a run, divide by M and use the exact binary XOR dynamics. A binary row at depth d is zero iff its whole remaining left-wall suffix vanishes (triangular invertibility). Thus the first cap-(M−1) row is after the maximum over all runs of 1+last, using zero for an all-zero run.

Reading linear time is necessary: an all-zero input and an input with a single unqueried M have different answers. There is also a deterministic one-pass memory obstruction, even for just one binary run of length 2H: extinction by depth H is equivalent to the first H bits equaling the second H bits. Two distinct first halves cannot share a streaming state, since appending one of them distinguishes the answers. So the linear-time in-place algorithm does not amount to a small one-pass summary of arbitrary streams.

## Replay

```js
function last(a,s=0,n=a.length) {
  let t=0;
  while(n>1) {
    const h=2**Math.floor(Math.log2(n-1)),m=n-h;
    let nonzero=0;
    for(let i=0;i<m;i++){
      const j=s+h+i;
      a[j]^=a[s+i];
      nonzero|=a[j];
    }
    if(nonzero){s+=h;t+=h;n=m;}
    else n=h;
  }
  return n&&a[s]?t:-1;
}
function handoff(x,M) {
  let hi=0;
  for(let i=0;i<x.length;) {
    if(x[i]!==0&&x[i]!==M){i++;continue;}
    const a=[];
    while(i<x.length&&(x[i]===0||x[i]===M))a.push(+(x[i++]===M));
    hi=Math.max(hi,last(a)+1);
  }
  return hi;
}
if(handoff([3,0,0,0,3,0,0],3)!==4)throw Error("million-gap witness");
```

Direct-fold cross-checks covered all 131,070 binary input tapes of lengths 1–16 and all 96,696 seven-cell integer tapes with cap 2, 3, or 4. The published million-gap witness again gives four folds. The algorithm detects a handoff once the capped row is supplied. It does not force such a row on arbitrary prime prefixes, or replace the shallow-wall and safe-anchor checks.
