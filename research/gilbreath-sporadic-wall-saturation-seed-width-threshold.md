# Saturated cooling seeds are unique above the width alone

In a width-d corridor with a binary right wall and a one in every g consecutive times, write L=d+g−1. The [sharp worst deadline](https://github.com/eliottcassidy2000/math/commit/ee5599fb4ed8ca667bcdaaed09d45970b66bd479) is (M−1)L when attainable, for starting cap M≥4. The [earlier uniqueness criterion](https://github.com/eliottcassidy2000/math/commit/149f25ff381c0810f2d111b531f838046551fe5e) required M>L. **In fact M>d suffices, independently of the wall gap budget.**

More precisely, in a saturated seed the rightmost starting M other than the leftmost column can only be in a position j≥M−1, using zero-based columns. At equality M=d any nonsingleton seed must therefore contain M in its very last column, and the wall must supply consecutive ones from time g−1 through g+d−3 inclusive. The threshold M>d is sharp uniformly, since even the unit wall has nonsingleton examples at M=d=4.

## Why the first pulse's travel time matters

The cited saturation theorem forces a seed in {0,M}, its first wall one at time s=g−1, and first pre-drop corner (M,1,…,1) at time s+d−1. An earlier wall one would finish the first cap drop before L, making full saturation impossible.

Take the rightmost nonleftmost starting M at column j. Everything to its right starts at zero and remains binary. The first wall pulse at time s cannot make column j+1 nonzero before time s+d−j−1: the wall is at column d and causal motion is at most one column per tick. (For j=d−1 this is exactly the wall's own time.) Thus column j cannot begin subtracting a one before the update into time s+d−j. At the pre-drop corner it has had at most j chances to subtract one. Its corner value is 1, so M−1≤j. This replaces the earlier time-only budget L−1 by a geometrically correct budget j≤d−1. At M=d every possible subtraction in that interval must occur, forcing the stated stretch of wall ones beside the last column. If M>d there is no nonleftmost M, so the only possible seed is (M,0,…,0). The [periodic Lucas packet](https://github.com/eliottcassidy2000/math/commit/dc108d5c07f4cda1da75f1ebd7d1ee13e357fb7b) still supplies existence whenever the known wall threshold permits it.

## Equality census for a unit wall

When d=M is a power of two and g=1, the canonical impulse reaches the first forced corner, and all seeds reaching the same corner at the same time have exactly its future. Enumerate from right to left: each column chooses initial value 0 or M, and its entire time history through the first corner is computed from the already fixed right neighbor. Discard any nonleftmost column whose corner height is not 1, then test that the leftmost column is M. No other starting alphabet is allowed by saturation. At width 32 the exact count is **29,933**, compared to 3, 7 and 60 at widths 4, 8 and 16. The algorithm visits 706,890 suffix nodes at width 32. The number of additional M entries is even: in the left corner's unmixed cap alphabet, all Pascal coefficients of order d−1 are odd, and the leftmost seed itself is M.

```js
function census(d,M){
  let count=0,nodes=0;
  function visit(right,k){
    nodes++;
    if(k===d-1){
      let x=M;
      for(let t=0;t<d-1;t++)x=Math.abs(x-right[t]);
      if(x===M)count++;
      return;
    }
    for(const x of [0,M]){
      const v=[x];
      for(let t=0;t<d-1;t++)v.push(Math.abs(v.at(-1)-right[t]));
      if(v.at(-1)===1)visit(v,k+1);
    }
  }
  visit(Array(d).fill(1),0);
  return {count,nodes};
}
const expected=[3,7,60,29933];
for(const [i,d] of [4,8,16,32].entries()){
 const r=census(d,d);
 if(r.count!==expected[i])throw Error(JSON.stringify([d,r]));
 console.log(d,r);
}
```

The main sharpening is deterministic and does not assume a prime-generated wall. The finite seed counts do not give a formula at or below width.