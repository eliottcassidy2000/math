# The admissible quadratic synchronizer family reaches eight consecutive gaps

[Gauss's square-offset synchronizer](./gauss-gilbreath-admissible-quadratic-pulse-synchronizer.md) uses half-gaps 4,5,7,9,…, whose first differences are 1,2,2,… . Allow the first difference to fall instead of rise. The full family with this fixed difference pattern and increasing tail is
```
g₁=h, g₂=h+s, g_m=h+s+2(m−2) for m≥2,    s=±1, h≥1, h+s≥1.
a₀=0, a_m=2[m²+(h+s−3)m+(2−s)] for m≥1.
```
The moving right boundary still consists of ones after the first append, for either sign. Among all such words, the literal maximum through **10,000,000** is **eight gaps**, uniquely at h=3, s=−1, starting at **8,050,261**. The literal nine-prime block is
```
8050261, 8050267, 8050271, 8050279, 8050291,
8050307, 8050327, 8050351, 8050379.
```
Its half-gap row is 3,2,4,6,8,10,12,14. The offsets after the origin are the shifted triangular numbers 2m(m−1)+6, a complementary quadratic chart to twice the squares. The smallest possible first cap is h=1, s=+1, with offsets 0,2,6,14,26,42,…; it has twelve literal five-gap realizations in the range and no six-gap realization.

## Exact admissibility classification

Every finite truncation is admissible if and only if either s=−1, or s=+1 with h not congruent to 2 mod 3. At 2 the offsets are even. For any odd prime p≥5, the quadratic tail covers only (p+1)/2 residue classes, and adding the zero origin can add at most one, still fewer than p. For p=3 the tail covers two classes. Adjoining zero is safe precisely when zero is already in the tail image, equivalently when its discriminant is a square modulo 3, including zero. For s=−1 the constant term in brackets is 3 so this always holds. For s=+1 it is 1, and the discriminant modulo 3 is (h−2)²−1. This fails exactly when h≡2 mod 3. In that case the first three marked gaps already cover all three residues together with the origin. As in the original note, a fixed admissible word can be forced to have no interlopers conditionally on the full prime-tuple conjecture; admissibility alone does not position it after a given anchored edge.

## Finite replay without a cap on h

The first two actual gaps uniquely determine both parameters. Loop over every consecutive triple, retaining those with |s|=1, and then extend with exact comparisons. No initial half-gap cap or admissibility filter is needed for this census.
```js
const X=10000000,A=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!A[p]){
 if(p>2)P.push(p);
 for(let j=p*p;j<=X;j+=p)A[j]=1;
}
const a=(h,s,m)=>2*(h*m+s*(m-1)+(m-1)*(m-2));
let best=0,where=[],capOne=0,capOneSix=0;
for(let i=0;i+2<P.length;i++){
 const h=(P[i+1]-P[i])/2,s=(P[i+2]-P[i+1])/2-h;
 if(Math.abs(s)!==1)continue;
 let m=2;
 while(i+m+1<P.length&&P[i+m+1]===P[i]+a(h,s,m+1))m++;
 if(m>best){best=m;where=[];}
 if(m===best)where.push([P[i],h,s,P[i+m]]);
 if(h===1&&s===1){if(m>=5)capOne++;if(m>=6)capOneSix++;}
}
if(JSON.stringify([best,where,capOne,capOneSix])!==
 '[8,[[8050261,3,-1,8050379]],12,0]')throw Error("replay");
```

The window is long enough to test a longer literal forcing word, not long enough to cool arbitrary large anchored edges. Neither the finite scan nor the conditional infinite family proves Gilbreath.
