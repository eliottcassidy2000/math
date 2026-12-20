# A third forced prime brackets the genuine CRT crossover within 10^-45

The [two-stage forced-prefix theorem](https://github.com/eliottcassidy2000/math/blob/6fc83709b7ac838b3dfaa1582f8c4e24e1280a15/research/gilbreath-crt-near-optimum-forced-prime-prefix.md) left a 10^-23 interval for the genuine length-23 supremum. There is a further forced prime: **4,998,521,519,209**. Keeping that prime and dispersing the next remainder reduces the interval width to **10^-45**.

For the precise upper endpoint, keep the first 127,945 fresh primes and 11,769,343; write S for their total weight, U−Vt for their advantage after adding one weight t, and W for the coefficient of xy on adding two weights x,y. Thus U,V and W are evaluated on this *updated* prefix, with V=4P₁−8P₂+4P₄ and W=4P₁−16P₂+16P₄. Put a=1/(4998521519209−27). Then the genuine supremum lies in [B₃−10^-45,B₃], where

    B₃=S+a+(U−Va)/(V−Wa).

Every winning bank with mass greater than B₃−10^-45 must retain this third marked group of primes. This is a certified bracket with an exact rational upper endpoint, not a claim of attainment.

## The third slot

On the updated prefix, interval arithmetic gives 27+V/U strictly between 4998521519147 and 4998521519148. By the single-reversal result, no winning bank may contain an additional weight ≥U/V. Trial division shows the first eligible prime is 4998521519209, and the next is 4998521519219. Write b for the second weight. The exact interval checks also give

    0 < U/V−a < 2.5·10^-24,    V>0.4,    −1<W<0.

The last remainder after a is t=(U−Va)/(V−Wa), so 0<t<2.5·10^-24. In particular B₃ lies below B₂ (since V−Wa>V), and B₂−B₃<a(U/V−a)/V<10^-23. Thus the preceding forced-prefix theorem applies to every candidate in the new narrow interval.

At total mass X in (B₃−10^-45,B₂], the earlier prefix leaves less than U/V to allocate. With a allowed, the majorizing relaxation uses (a,X−S−a), and has advantage at most 16·10^-45, by its affine slope. With a omitted, the most concentrated relaxation uses (b,X−S−b). The residuals are positive and below the next available caps; the latter follows already from a−b<5·10^-25 and U/V−a<2.5·10^-24, or directly from the next prime. Replacing the first pair by the second loses at least (a−b)(b−(X−S−a))/8 by the existing strict pair-transfer bound. Here a−b>3·10^-25 and b−(X−S−a)>10^-13, so the loss exceeds 3·10^-39, far more than the available slack. If desired, one may use a fractional slot with cap b and a second slot also of cap b as an upper relaxation; it has the same maximizing pair because the leftover is smaller than b. Hence this prime is forced. When it is present the affine bound also rules out X>B₃.

Conversely, append the exact prime corresponding to a and distribute mass t−10^-45 over arbitrarily large distinct primes, as in the [dispersion construction](https://github.com/eliottcassidy2000/math/blob/9d269a123a7383314cf0025683ee952d6d6eb6c2/research/euler-gilbreath-crt-real-bank-near-relaxed-budget.md). The quadratic loss is at most 18(2.5·10^-24)²<1.2·10^-46, less than the linear margin 0.4·10^-45. The remainder t is greater than 10^-45 (also certified by the code). Thus finite banks win with total mass tending to the lower endpoint.

## Exact added certificate

Reuse primeFill with the products field as in the preceding forced-prefix note. Its rounded endpoints have scale N=10^45. The added comparisons use only integers; in particular no floating approximation is used to pick the new prime.

```js
const N=10n**45n,d=11769343n-27n;
const Z=primeFill().products.map((p,i)=>{
  const [L,H]=p.map(BigInt), k=[1n,2n,4n][i];
  return [L*(d-k)/d,(H*(d-k)+d-1n)/d];
});
const U=[-N+4n*Z[0][0]-4n*Z[1][1]+Z[2][0],-N+4n*Z[0][1]-4n*Z[1][0]+Z[2][1]];
const V=[4n*Z[0][0]-8n*Z[1][1]+4n*Z[2][0],4n*Z[0][1]-8n*Z[1][0]+4n*Z[2][1]];
const W=[4n*Z[0][0]-16n*Z[1][1]+16n*Z[2][0],4n*Z[0][1]-16n*Z[1][0]+16n*Z[2][1]];
const start=4998521519148n,newP=4998521519209n,next=4998521519219n,D=newP-27n;
if(28n+V[0]/U[1]!==start||28n+V[1]/U[0]!==start)throw Error("eligible prime floor");
function prime(n){
 if(n%2n===0n)return n===2n;
 for(let i=3n;i*i<=n;i+=2n)if(n%i===0n)return false;
 return true;
}
for(let p=start;p<=next;p++)if(prime(p)!==(p===newP||p===next))throw Error("prime gap");
const lo=U[0]*D-V[1], hi=U[1]*D-V[0];
if(5n*V[0]<=2n*N||W[0]<=-N||W[1]>=0n||
   4n*10n**24n*hi>=10n*V[0]*D||
   lo*N<=V[1]*D-W[0])throw Error("tail bounds");
```

The final test uses t=(UD−V)/(VD−W), so the certified strict lower bound t>1/N follows. The iteration is a comparison of weighted residue phases on prescribed fixed supports, not actual consecutive-prime attainment.
