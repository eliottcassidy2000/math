# Exactly twelve frequencies repair the 136-point rank-eight quadric

December 11, 2026. The [eleven-frequency lower bound](https://github.com/eliottcassidy2000/math/commit/0202e18e4148abbe48ecfb81249aefe71ab111ec) is sharp. The rank-eight supports now have exact repair costs: **10** for 120 odd frequencies ([symplectic simplex](https://github.com/eliottcassidy2000/math/commit/2bf7c0e2218fa70271801fddb9e9560fa207dbf5)), and **12** for 136 odd frequencies. Counts here include every exterior frequency that carries a nonzero coefficient. The lift below does not require a convention about a specially free frequency.

Write x as four binary pairs and let j(x) be the number of **nonzero pairs**. Set h(x)=1−(j(x) mod 2). The Boolean function indicating a nonzero pair (a,b) is a+b+ab, so h is an affine translate of 1+Σ a_i b_i, with nondegenerate polar rank eight and 136 ones. Affine changes of frequency coordinates preserve Walsh divisibility and transport the witness to any nondegenerate quadratic with 136 ones.

The complete lift is only five integers:
     
    j(x):       0  1  2  3   4
    w(x):       1  2  7  0  29
     
Its parity is h. Outside the odd support only the exactly-one-active-pair points carry nonzero coefficients: the union of the four punctured binary two-planes in the direct sum, giving 4×3=12 corrections, each with coefficient 2. The four planes are the orthogonal symplectic blocks of the polar form. The construction is symmetric under permutations of the four blocks and under invertible linear substitutions in each block.

For an additive character nontrivial on k of the four blocks, its sum over the three nonzero points of a block is −1 if nontrivial and 3 if trivial. Thus the contribution of the j-th shell is the coefficient of z^j in (1+3z)^(4−k)(1−z)^k. Dotting these five coefficients with (1,2,7,0,29) gives Walsh values 2752, −640, 256, −128, 64 for k=0,…,4, all divisible by 64. This is an elementary five-row character certificate; the replay also checks all 256 unsummarized transforms.

The lower bound from Lagrange excludes eleven on the 136-point side, so this certificate proves the optimum rather than merely giving an upper bound. Tensoring with the constant-one vector on a radical of dimension s gives exactly 12·2^s on every rank-eight word of this side that is constant on its radical: restriction to the parallel eight-flats supplies the matching lower bound. This does not settle the nondegenerate rank-ten bounds.

## Replay

```js
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const V=Array.from({length:256},(_,x)=>x);
const blocks=x=>[0,1,2,3].filter(i=>(x>>(2*i))&3).length;
const h=x=>1-blocks(x)%2;
const w=x=>[1,2,7,0,29][blocks(x)];
const S=V.filter(x=>!h(x)&&w(x));
if(S.length!==12||V.filter(h).length!==136||V.some(x=>w(x)%2!==h(x)))throw Error("support");
const W=V.map(y=>V.reduce((s,x)=>s+(pop(x&y)%2?-w(x):w(x)),0));
if(W.some((val,y)=>val!==[2752,-640,256,-128,64][blocks(y)]||val%64))throw Error("Walsh");
console.log({corrections:S.length, uniqueWalsh:[...new Set(W)]});
```
