# Square-axis stretch: the smallest absolute gap loses at infinitely many budgets

[Shannon's square-axis theorem](https://github.com/eliottcassidy2000/math/blob/3b78489f082d9285ee3c6c3faf4eb0f52d64a096/research/mondrian-square-axis-scales-sharp-768-pell-gap.md) proves that the least absolute normalized gap with multipliers u=x²,v=y² is 32, only at signed difference −32, and all such solutions are strict. This is the 24-piece affine pattern, not the growing square ladder. In the ordinary prescribed-valuation problem, linear Bézout progressions ensure eventual aspect-optimality of the least gap. **That conclusion fails when the multipliers must actually be squares.** There are arbitrarily large integer product caps at which *every* attainable gap-32 layout loses in relative aspect. There are also infinitely many caps at which gap 32 is optimal.

## Same Pell scaling, opposite aspect behavior

Put K=672·275, d=672x²−275y², z=672x+√K y and N=672d. For positive x,y we have z²>|N|, and
```
xy = (z² − N²/z²)/(4·672·√K).
aspect = ((1+|N|/z²)/(1−|N|/z²))².
```
The growth unit λ=202119548401+470172621√K has norm one. Multiplication of z by λ is Shannon's integral determinant-one map on (x,y), preserving d. The inverse is integral as well, although it need not carry the positive quadrant into itself.

Compare the min-gap witness (87,136), d=−32, with the larger-gap seed (1234,1929), d=5757. Their actual normalized shorter sides are 5,086,368 and 1,023,286,275. The larger-gap seed has smaller aspect excess, since 5757/1023286275 < 32/5086368. Multiplying both z-values by λ^j scales their ratios |N|/z² by the same factor, so this strict comparison persists.

At the cap X_j=(xy)² of the j-th larger-gap witness, any feasible gap-32 point has z strictly below the larger-gap z: at a common z its |N| is smaller, hence its product xy is larger, and that product increases with z at fixed N. Apply λ^(−j). If the reduced gap-32 point has x≤0, its reduced z is at most √(672·32), already below the min-gap seed. Otherwise its y is positive as its norm is negative. Its reduced z is below 672·1234+√K·1929 and consequently its reduced x is less than 1300, using x=(z−672·32/z)/1344 and √K<430. The finite replay below proves that the only positive gap-32 point with x≤1300 is (87,136). Therefore every feasible gap-32 candidate at X_j has aspect at least that of the j-th min-gap witness. The larger-gap witness strictly beats them all.

The positive larger-gap orbit is strict for all but finitely many j. Its multiplier ratio x²/y² is strictly changing: z grows and N≠0, so the displayed aspect ratio strictly decreases without ever changing sign. Each of the finitely many forbidden affine ratios can thus remove at most one orbit point. In fact the starting ratio is already strict: y=1929=3·643, x is not divisible by 643, and the 24 width factors and per-tile area use only 2,3,5,7,11. This applies to the square-tile diagonal as well as rotated pairs. Both Pell orbits retain coprime roots when started from these witnesses.

Conversely, at the product cap of any gap-32 witness itself, no bigger absolute gap can beat it. An improvement would require a smaller r=|N|/z² but no smaller |N|, hence strictly larger z² and strictly larger 1−r². This increases xy=z²(1−r²)/(4·672√K), exceeding the cap. Thus the same square-axis family exhibits both outcomes infinitely often, not just a finite delay.

## Replay

```js
const B=672n,C=275n,R=202119548401n,S=470172621n,K=B*C;
const d=(x,y)=>B*x*x-C*y*y;
const H=(x,y)=>{let a=B*x*x,b=C*y*y;return a<b?a:b};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const a=87n,b=136n,x=1234n,y=1929n;
if(R*R-K*S*S!==1n||d(a,b)!==-32n||d(x,y)!==5757n)throw Error("Pell data");
if(d(x,y)*H(a,b)>=32n*H(x,y)||gcd(x,y)!==1n)throw Error("comparison");
const roots=[];
for(let u=1;u<=1300;u++){
 const h=672*u*u+32;
 if(h%275!==0)continue;
 const v=Math.floor(Math.sqrt(h/275));
 if(275*v*v===h)roots.push([u,v]);
}
if(JSON.stringify(roots)!=="[[87,136]]")throw Error("minimum-gap orbit reduction");

```

The key distinction is that linear Bézout steps have bounded additive spacing in the shorter side, while this Pell orbit has bounded *multiplicative* spacing; the resulting competition repeats under the same unit. No claim is made that d=5757 is the global optimizer at those caps, only that it beats every minimum-gap board.
