# The exact integer budget penalty at rational-address determinant thresholds

**Proved (address geometry).** In an integer column, a pair of rational addresses of absolute determinant d costs at least `1+√(1+2dn)`, rather than the continuous-lattice threshold `√(2dn)`. The additive cost tends to exactly one on explicit integer rows for each d. There is a parity-dependent integer envelope, and pairs within a bounded budget of the continuous threshold must have one bounded denominator and one denominator within a bounded distance of half the budget. This is complementary to the [exact all-column coverage boundary](https://github.com/eliottcassidy2000/math/commit/d93b0d4bef7e23b4eaffa6b5cfe3da99eb585d39) and the [Haar fan counts](nemenyi_erdos699_six_address_fan_law_20261211.md).

## Exact integer envelope and witnesses

Use reduced h/q in [0,1/2], `u=nh−qj`, cost `2q+|u|`, with `1≤j≤n/2`. For integer budget Y≥8 set `Q=floor(Y/2)` and r=Y−2Q∈{0,1}. For two addresses write a≤b for their positive denominators. If they have absolute determinant d≥1, then

    dn ≤ b|u_a|+a|u_b| ≤ Y(a+b)−4ab
       ≤ F(Y) := Q(Y−2)+r.

The middle expression is bilinear in a,b on [1,Q]². Its unique maximizing unordered corner is (1,Q): at (1,1) it is 2Y−4, at (Q,Q) it is 2Qr, and both are strictly smaller for Q≥4. Because the expression is affine in each argument, interpolation between the corners also proves no other unordered maximizer. Thus

    F(2Q)=2Q(Q−1),   F(2Q+1)=2Q²−Q+1,
    F(Y)≤Y²/2−Y,

and the stated additive lower bound follows. For a real budget use its floor first.

Equality in the envelope requires exactly the fractions 0/1 and d/Q with j=Y−2 and n=F(Y)/d: the only denominator-one fraction is 0/1, its residual is −j, and the opposite saturated residual of the second is r. These data give equality whenever d divides F(Y), gcd(d,Q)=1, 2d≤Q and 1≤Y−2≤n/2. Conversely these conditions, including reducedness and the column range, are necessary. In particular the upper envelope for even budgets is attained for every fixed d on all sufficiently large Q≡1 mod d, at

    n=2Q(Q−1)/d,    j=2Q−2,    Y=2Q,
    Y−√(2dn)=1+O(1/Q).

The first possible budget for determinant d is exactly 2Q on these examples, because F increases strictly and F(2Q−1)<dn. For d=2,3,4 the fan law makes the same budget **the exact first appearance of d+2 addresses** on the indicated column: the scaled budget is eventually below the next determinant threshold, and all lower maximal determinants have at most d+1 addresses. The family also attains the pair bound for d=5 and contains the d+2 forced fan vectors there since its extremal pair is congruent modulo d; this does not require classifying all index-five pairs.

## What survives a bounded excess

Suppose d≥1 and C is fixed while Y grows, with `Y−√(2dn)≤C`. Then `Δ=Y²/2−dn=O_C(Y)`. The two denominators must satisfy

    a=O_C(1),    t=Y/2−b=O_C(1).

Indeed, if b≤Y/4 then the bilinear expression is at most Y²/4, as seen on the real square [0,Y/4]², which is too small. For b>Y/4 the expression decreases in a, so bounding it by its value at a=1 forces t=O_C(1). Returning to the exact envelope at b=Y/2−t then forces a=O_C(1), since the coefficient of a in the deficit is Y−4t. The residual |u_b|≤2t is bounded. For sufficiently large Y the large contribution b|u_a| dominates a|u_b| (otherwise dn is bounded). Set σ=sign(u_a) and write `r_1=Y−2a−|u_a|`, `r_2=2t+σu_b`. Then the signed determinant gives the exact defect identity

    Δ=Y(a+t)−4at + b r_1 + a r_2,

where all deficit terms following Y(a+t)−4at are nonnegative. Consequently `r_1=O_C(1)`: the small-denominator address has |u_a|=Y−O_C(1), whereas the large-denominator address has bounded residual. This describes the integer pairs in a bounded additive window, rather than merely excluding exact continuous saturation. It makes no claim anyone supplies a suitable common prime.

## Replay

Expect 583,200 denominator-pair bound checks, 822 explicit parity-envelope saturations, and 1,184 exact column fan checks.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
let checks=0,extreme=0;
for(let Y=8;Y<=240;Y++){
 const Q=Y>>1,F=Q*(Y-2)+Y-2*Q;
 for(let a=1;a<=Q;a++)for(let b=a;b<=Q;b++){
  const g=Y*(a+b)-4*a*b;
  if(g>F||(g===F)!==(a===1&&b===Q))throw Error([Y,a,b,g,F]);
  checks++;
 }
 for(let d=1;2*d<=Q;d++)if(F%d===0&&gcd(Q,d)===1){
  const n=F/d,j=Y-2;
  if(j>n/2||2+Math.abs(j)!==Y||2*Q+Math.abs(d*n-Q*j)!==Y)throw Error("equality");
  extreme++;
 }
}
let fans=0;
for(const d of [2,3,4,5])for(let k=5;k<=300;k++){
 const Q=1+k*d,Y=2*Q,n=2*Q*(Q-1)/d,j=2*Q-2,A=[];
 for(let q=1;q<=Q;q++){
  const h=Math.round(q*j/n);
  if(gcd(h,q)===1&&h>=0&&2*h<=q&&2*q+Math.abs(h*n-q*j)<=Y)A.push([q,h]);
 }
 if(A.length<d+2||d<=4&&A.length!==d+2)throw Error([d,k,A]);
 if(A.filter(([q,h])=>2*q+Math.abs(h*n-q*j)<Y).length>=A.length-1)throw Error("threshold");
 fans++;
}
console.log({checks,extreme,fans});
```
