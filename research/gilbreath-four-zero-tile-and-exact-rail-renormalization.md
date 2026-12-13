# The four-zero tile and the prime-3 staircase: two exact views

## The tile is a rotated triangular potential

Use cell coordinates i,j in Z. Set u=i+j-1 and v=i-j. The user’s two diagonal values are u and v/2. The central four cells (0,0),(1,0),(0,1),(1,1) read exactly (-1,0),(0,1/2),(0,-1/2),(1,0). In every cell,

    u(v/2) = binom(i,2) - binom(j,2).

The rotated address is precisely the integer checkerboard u+v odd: its inverse is i=(u+v+1)/2, j=(u-v+1)/2, and the product is therefore always integral. This is the two-coordinate version of the June [parity-routed triangular factorization](https://github.com/eliottcassidy2000/math/commit/17eca360f59d50a7f18e8e325db16a87a6f6bc91): exactly one of u and v can take the divide-by-two without leaving the integers. Along j=0 or 1 we see two copies of the triangular sequence; along i=0 or 1 we see their negatives. Reflection in either line i=1/2 or j=1/2 preserves the corresponding potential, so the outer parts extend in all four directions. A coordinate freeze is literally currying: given j, the whole horizontal row is one triangular potential plus the stored constant -binom(j,2). Its mixed square difference is zero.

The projective direction z=u/v lives in the chart of the Riemann sphere (including infinity); the Cayley-style change z -> (z+1)/(z-1) is exactly (2i-1)/(2j-1), as a homogeneous identity. This genuinely transports directions and the checkerboard lift supplies the missing integer scale. It is not a map from that sphere to the actual prime array: the ratio alone does not determine the product's magnitude. Compare the March [marked Möbius symmetries](https://github.com/eliottcassidy2000/math/commit/84a158352c2cc537e42afbdb45160607e436cad2) and the December [three sphere charts](https://github.com/eliottcassidy2000/math/commit/8b64c968f423a3b237d78dce1e41edd9beb2ae1f).

## One seed, two operators

On the additive side remove one unit from the all-one line. Under the linear Pascal update A=I+S, its **defect** is one point seed and the row at time d has coefficients binom(d,j). Equivalently, repeated discrete integration of the constant unit tape, using the zero boundary before the first index, gives S_d(n)=binom(n+d-1,d); the twofold integral is the triangular sequence. The stacked-simplex count in the repository is S_d(n)+(k-1)S_d(n-1), so holding k=1 changes dimension and holding d=2 changes the polygonal parameter. This is the [stacked-chamber count](https://github.com/eliottcassidy2000/math/commit/f2646e7db783955d296fa8db68897b85b2241302), not an assertion that nonlinear differences invert Pascal addition. Modulo 2 the linear addition and subtraction symbols coincide; over the integers unsigned differences fold at their midpoint and that equivalence no longer holds.

## Exact rail reduction for the staircase in the picture

Let D denote absolute forward difference. Consider a first-gap row with the literal even-index rail (x_0=1), (x_{2j}=2) for (j>=1), and arbitrary positive even entries (x_{2j+1}=2b_j). For every t for which the entries exist:

    (D^(2t) x)_0 = 1,
    (D^(2t) x)_(2j+1) = 2 (D^t b)_j,
    (D^(2t+1) x)_0 = |1-2 (D^t b)_0|.

At t>=1 every other even-index entry of the even-time row is zero.

Proof: for integers a,c, the two-step value through an intermediate b is ||a-b|-|b-c||. Equal endpoints return zero, adjacent endpoints always return one, and an intermediate at or below both endpoints returns their absolute difference. On the first even rail the endpoints are 1,2 at the left and 2,2 elsewhere, so it becomes 1 followed by zeros regardless of the other rail. These outputs reproduce that rail for all future even times. For the odd rail the intermediates start at 2, at or below its entries, and after one step are 0, again below them. Thus each two-step update on that rail is ordinary D. The odd-time boundary formula is the next one-step read. This upgrades a cap inequality into an exact currying of the shape: one whole rail is fixed once, and all dependence on the other rail is the same operation at half the space and time scale.

In the pictured prefix the gap row is `1,2,2,4,2,4,2,4`. Its halved odd rail is `1,2,2,2`: precisely a single missing unit in an otherwise constant row of twos. It differences to `1,0,0`, and then propagates its first 1. The displayed staircase follows. An infinite extension of this rail pattern would give the left-edge claim, but actual primes are not known to have this absorbing pattern at arbitrary depths. The relevant rigorous comparison is [Chase–Hunter–Tao’s deterministic inverse analysis](https://arxiv.org/html/2607.08712v1#S1.SS4), which isolates long zero and two-height traps under its hypotheses. Our conditional rail equality supplies one concrete chart, not the required prime-wide entrance or an exclusion of their other traps.

## Rule 30: the same zero seed, with the missed term exposed

For a binary Rule 30 tape, take h_i=1 to mean a zero planted in an all-one background. The next actual output is exactly

    y_i = h_(i-1) XOR (h_i AND h_(i+1)).

Thus a single hole becomes a shifted point seed on a zero background in one step, and an arbitrary hole set does so as a shifted copy **iff it has no adjacent holes**. Two neighbouring holes produce the additional local term. This gives a genuine one-step Zeckendorf/Ferrers interface: no adjacent marked positions, with a finite tape checker that retains only the previous bit (plus an absorbing rejection state). It is the same boundary dependence as the [curried Fibonacci seam](https://github.com/eliottcassidy2000/math/commit/0642c3488ef56d4abc26ffa159b7d0bffb0b5de9), rather than a claim that Rule 30’s later evolution remains linear or that it establishes a universal Turing-machine result. Rule 90’s additive point seed persists under superposition; Rule 30’s mixed term is exactly where naive superposition first fails.

### Replay

The checks cover 6,561 signed cells, 105,252 even-time rail rows, and 90,104 local Rule 30 updates.

```js
function D(a){return a.slice(1).map((b,i)=>Math.abs(a[i]-b));}
let rand=1920;function random(m){rand=(Math.imul(rand,1664525)+1013904223)>>>0;return (rand>>>12)%m;}
let rail=0,rule=0,tile=0;
for(let k=0;k<4096;k++){
 const b=Array.from({length:1+random(48)},()=>1+random(20));
 let a=[1,...b.flatMap(x=>[2*x,2])],q=b.slice(),t=0;
 while(a.length){
  if(a.some((x,i)=>i%2?x!==2*q[(i-1)/2]:x!==(i===0?1:t===0?2:0)))throw Error('row');
  if(a[0]!==1||a.filter((_,i)=>i%2).some((x,i)=>x!==2*q[i]))throw Error('rail');
  if(a.length>1&&D(a)[0]!==Math.abs(1-2*q[0]))throw Error('edge');
  a=D(D(a));q=D(q);rail++;t++;
 }
}
for(let i=-40;i<=40;i++)for(let j=-40;j<=40;j++){
 const u=i+j-1,v=i-j; if(u*v/2!==(i*(i-1)-j*(j-1))/2||(u+v)%2===0)throw Error('tile');tile++;
}
for(let n=3;n<=12;n++)for(let x=0;x<1<<n;x++){
 const bit=i=>x>>((i+n)%n)&1;
 for(let j=0;j<n;j++){
  const [u,v,w]=[bit(j-1),bit(j),bit(j+1)];
  if(((u^1)^((v^1)|(w^1)))!==(u^(v&w)))throw Error('Rule 30');rule++;
 }
}
console.log({rail,rule,tile});
```
