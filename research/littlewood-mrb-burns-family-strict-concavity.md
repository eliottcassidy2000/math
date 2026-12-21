# Burns's word-complexity MRB family is strictly concave on a≥1

This proves the strict concavity conjecture posed in [Burns's note on the linear word-complexity family](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM). The middle range is proved by a reproducible finite integer certificate, not by sampled derivatives. It does not extend concavity to a=0; [Erdős's archive result](https://github.com/eliottcassidy2000/math/blob/b27205538e13496da7f15f6073a6204ef75231a1/research/erdos-mrb-burns-family-smooth-nonanalytic-corner.md) finds strict convexity there.

Set C(a)=Σ_{n≥1}(−1)^n((1+a(n−1))^(1/n)−1). For a>0 the paired series is normally convergent in a small complex neighborhood of a: for large real x the x-derivative of the pair input is O(log x/x²), uniformly on compact subsets of Re a>0. This follows by differentiating log(1+a(x−1))/x. Thus we can differentiate the paired sum, and obtain
    C''(a)=−g_a(2)+g_a(3)−g_a(4)+g_a(5)−⋯,
    g_a(x) = (x−1)³/x² · (1+a(x−1))^(1/x−2).
The individual g_a(x) tend to zero. The alternating derivative series therefore has the same value as the paired derivative series.

## Uniform tail and the whole large-a range

The x-log-derivative of g is
    3/(x−1)−2/x−log(1+a(x−1))/x² + (1/x−2)a/(1+a(x−1)).
It decreases with a, since its a-derivative is the sum of two negative terms for x≥4. At a=1 it equals 3/(x−1)−4/x+(1−log x)/x²<0 for x≥4. Thus the tail from x=4 decreases for every a≥1. This is the key even/odd fold: truncating C'' at an odd index ≥5 always gives an upper bound for the full series, not just a numerical estimate.

For a≥5, g_a(3)/g_a(2) is strictly decreasing, by its logarithmic derivative
    −(10/3)/(1+2a)+(3/2)/(1+a)<0.
At a=5 the ratio is below one, exactly by 9⁶·11¹⁰>32⁶·6⁹. Therefore C''(a)<0 there, pairing all terms beginning at 4.

## Exact interval certificate on [1,5]

Use the 800 closed intervals [j/200,(j+1)/200], 200≤j≤999. Each g_a(n) decreases in a. For an upper bound on C'', truncate at n=51 and use the left endpoint for each positive term and the right endpoint for each negative term. Take rational outward bounds at integer scale 10¹⁰. If b=200+j(n−1), the scaled root r brackets (b/200)^(1/n) exactly by testing the two inequalities 200 r^n≤b(10¹⁰)^n<200(r+1)^n. Any floating-point initialization below is merely a search hint: the certified bracket is found and checked by integer inequalities. Scaling the rational prefactor gives lower and upper integer bounds with the indicated floors and ceilings.

The largest certified upper numerator is **−8,338,376** at j=200. Hence the derivative is strictly negative on all [1,5].

```js
const S=10000000000n,D=200n,N=51;
const power=Array.from({length:N+1},(_,i)=>S**BigInt(i));
function box(j,n){let p=BigInt(n),b=D+BigInt(j)*(p-1n),r=BigInt(Math.floor(Number(S)*(Number(b)/Number(D))**(1/n))),z=b*power[n];
while(D*r**p>z)r--;while(D*(r+1n)**p<=z)r++;
const top=(p-1n)**3n*D*D,bot=p*p*b*b;
return [r*top/bot,((r+1n)*top+bot-1n)/bot];}
let old=Array.from({length:N-1},(_,i)=>box(200,i+2)),worst=-S,where=0;
for(let j=200;j<1000;j++){
 let now=Array.from({length:N-1},(_,i)=>box(j+1,i+2));let u=0n;
 for(let n=2;n<=N;n++)u+=n%2?old[n-2][1]:-now[n-2][0];
 if(u>worst){worst=u;where=j}old=now;
}
if(worst>=0n||9n**6n*11n**10n<=32n**6n*6n**9n)throw Error("certificate");
console.log([String(worst),where]);
```

For an independent check of the already-established monotonicity: as a→∞, C(a)=sqrt(1+a)−1+O(a^(1/3)). For a≥5 the raw terms beyond n=2 decrease with n≥3, since log(1+a(x−1))>x/(x−1) there, and their alternating tail is bounded by the n=3 term. Thus C(a) is unbounded above. A strictly concave differentiable function unbounded above on a half-line must have strictly positive derivative throughout that half-line. This also recovers the minimum at a=1 without requiring a separate sign test for C'.

This is a result for Burns's real parameter family, not a rationality claim about C(1). The midpoint/signed-curvature analogy is precisely in the pairing and in the certified remainder; the proof uses neither a word-complexity conjecture nor a transfer from the Moore graph.
