# A tighter square-root collision family in the sevenfold Chan–Pak profile

The [square-root collision note](https://github.com/eliottcassidy2000/math/blob/c4164ff7745a3c3e0172a3b7859c9e93bd47517a/research/chan-pak-sevenfold-square-root-collision-scale-sharp.md) gave a universal lower liminf of 9/sqrt(124)=0.808223859… and an explicit upper value 0.846015105…. An alternative exact suffix pair improves the upper value to **0.811387222…**. Consequently the best constant, defined as the liminf over all distinct colliding addresses, is now bracketed within 0.003164.

Use 24-bit suffixes A=8,290,302, A'=8,388,609. Their difference D=98,307 is divisible by 9, and their reversed integer difference is K=387. They are chosen to nearly minimize the reversed difference: A=2(2^22−1−3·2^14) and A'=2·2^22+1. The two highest bits of the defect 3·2^14 are adjacent; the wrap is far enough away that its reversed weight is small. The exact unchecked-by-size ingredient is that the affine correction also has a legal integer prefix.

For j=4 mod 42, j≥4, put r=2^j and t=(338613r−49344)/387. This is an even positive integer: the numerator is divisible by 774 at j=4, and 2^42≡1 mod 387. At addresses v=(2^24 t+A)r, w=(2^24 t+A')r, splitting the reversed suffix away from the common *even* prefix gives
```
g(w)−g(v) = −387t + 98307r −49344.
22(w−v)+9(g(w)−g(v)) = 0.
```
For the first equality, the reversed difference of A r and A' r padded to 24+j bits is still 387. The even-prefix boundary term is zero. Appending j zeros changes the difference of the two suffix reads to D r+g(A')−g(A)+1−D; the constant is −49344. This proves an exact equality, not just approximate cancellation. The limit ratio is
```
(w−v)/sqrt(v) → sqrt(98307²·387/(2^24·338613))
                = sqrt(9·98307·387/(31·2^24)).
```

Exact replay:
```js
function g(w){let z=1n;while(w){const u=w>>1n;if(!(w&1n))z+=u+(u&1n);w=u;}return z;}
function R(w,n){let v=0n;while(n--){v=(v<<1n)|(w&1n);w>>=1n;}return v;}
const A=8290302n,Ap=8388609n,B=1n<<24n,D=Ap-A;
if(R(Ap,24)-R(A,24)!==387n||g(Ap)-g(A)+1n-D!==-49344n||(1n<<42n)%387n!==1n)throw Error("suffix");
for(let j=4n;j<=214n;j+=42n){
 const r=1n<<j,Z=(31n*D/9n)*r-49344n,t=Z/387n;
 if(Z%774n)throw Error("prefix");
 const v=(B*t+A)*r,w=(B*t+Ap)*r;
 if(22n*(w-v)+9n*(g(w)-g(v)))throw Error("collision");
}
```
The remaining task is to decide whether suffix shapes can approach the universal lower bound while also admitting the exact congruence on the prefix. A geometric near-equality need not satisfy that arithmetic condition.
