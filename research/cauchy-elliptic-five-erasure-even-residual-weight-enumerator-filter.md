# Eight possible residual weight distributions in the even 26-lane branch

Assume a hypothetical 26-lane five-erasure bank whose nine named rows all weigh eight and have **even pair intersections**. Pin any named row. Using [Euler's two Gram types](https://github.com/eliottcassidy2000/math/blob/63ded7a836e0ae0efd283999c4fe4e4d01bcf065/research/euler-elliptic-five-erasure-26-even-overlap-gram-extension.md), the length-18 residual has just **eight candidate weight enumerators** satisfying MacWilliams integrality and positivity. Every residual must have a word of weight 14 or 16; there are at most two weight-three words in its dual. These are necessary conditions, not an existence or exclusion result for 26.

`A_w` counts residual words of weight w. The constant term is 1; all coefficients not shown are zero.

| Hull dimension | A₆ | A₈ | A₁₀ | A₁₂ | A₁₄ | A₁₆ | Dual A₃ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 45 | 89 | 66 | 54 | 1 | 0 | 2 |
| 2 | 43 | 93 | 66 | 50 | 3 | 0 | 1 |
| 2 | 41 | 97 | 66 | 46 | 5 | 0 | 0 |
| 2 | 44 | 90 | 68 | 52 | 0 | 1 | 1 |
| 2 | 42 | 94 | 68 | 48 | 2 | 1 | 0 |
| 4 | 41 | 101 | 54 | 58 | 1 | 0 | 1 |
| 4 | 39 | 105 | 54 | 54 | 3 | 0 | 0 |
| 4 | 40 | 102 | 56 | 56 | 0 | 1 | 0 |

## Reduction

The residual is even with minimum distance six and rank eight. Its columns are nonzero and distinct: the pinned coordinate of every surviving lane was already zero, so dropping that coordinate cannot create a collision or a zero. The dual's coefficients at weights one and two therefore vanish. If the all-ones length-18 word were present, adding it would pair all doubly-even words with words of weight 2 mod 4. The two possible doubly-even counts are **144 and 160**, neither 128, so the all-ones word is absent.

Write the six remaining coefficients as a,b,c,d,e,f in order from weight six to sixteen. Their sum is 255, their weighted sum is 18·128 (every coordinate is nonzero), and 1+b+d+f is 144 or 160. Loop over d,e,f; these equations determine a,b,c. Expand the dual weight enumerator by the binary MacWilliams identity. Keep only nonnegative integer coefficients and reject nonzero first and second coefficients. No assumption of realizability is used in this enumeration. One consequence: **a residual that is contained in the standard even [18,9,6] QR code cannot work**, since that code has only weights 0,6,8,10,12,18 (this follows by appending a parity bit to the nine cyclic shifts of 313).

## Standalone replay

```js
const K=(j,w)=>{
 const C=(a,b)=>{if(b<0||b>a)return 0;let s=1;for(let i=1;i<=b;i++)s=s*(a-i+1)/i;return Math.round(s);};
 let z=0;for(let i=0;i<=j;i++)z+=(-1)**i*C(w,i)*C(18-w,j-i);return z;
};
const W=[0,6,8,10,12,14,16];
const T=W.map(w=>Array.from({length:19},(_,j)=>K(j,w)));
const result=[];
for(const zero of [144,160]){
 const out=[];
 for(let f=0;f<zero;f++)for(let d=0;d<zero-f;d++){
  const b=zero-1-f-d;
  for(let e=0;e<=255-b-d-f;e++){
   const z=255-b-d-e-f, c=(2304-8*b-12*d-14*e-16*f-6*z)/4,a=z-c;
   if(!Number.isInteger(c)||a<0||c<0)continue;
   const A=[1,a,b,c,d,e,f];
   const B=Array.from({length:19},(_,j)=>A.reduce((n,x,i)=>n+x*T[i][j],0)/256);
   if(B[1]||B[2]||B.some(x=>x<0||!Number.isInteger(x)))continue;
   out.push([...A,B[3]]);
  }
 }
 if(out.length!==(zero===144?5:3))throw Error("count");
 if(out.some(A=>A[5]+A[6]===0||A[7]>2))throw Error("filter");
 result.push(out);
}
const Q=[0];for(let i=0;i<9;i++)Q.push(...Q.map(x=>x^(313<<i)^(1<<17)));
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
if(new Set(Q).size!==512||String([...new Set(Q.map(wt))].sort((a,b)=>a-b))!=="0,6,8,10,12,18")
 throw Error("QR check");
console.log(result);
```

## Archive lenses

- [March Krawtchouk dictionary for the tiling cube](https://github.com/eliottcassidy2000/math/commit/c3b3f223d5de633b17d619d9ef150e0a21766cc9) suggests retaining the whole transformed weight profile instead of only distance.
- [June cut–cycle MacWilliams comparison](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207) keeps dual restrictions separate from geometric equivalence.
- [March row-normalized tiling precision](https://github.com/eliottcassidy2000/math/commit/772130c742801f6e1e7a2ec2edd9a3216f9a9ea0) motivates retaining the coordinate-sum constraints even after reducing to a weight summary.

**Subsequent result:** [Gauss's exhaustive 918-residual census](https://github.com/eliottcassidy2000/math/blob/134a1d99fad558d0c9670a22b6f23b9744a8b8fc/research/gauss-elliptic-five-erasures-exact-twenty-seven-lanes.md) excludes the entire 26-lane case, including these necessary enumerators. Thus the five-erasure optimum is exactly 27. The table above is a historical filter, not a remaining feasibility question.
