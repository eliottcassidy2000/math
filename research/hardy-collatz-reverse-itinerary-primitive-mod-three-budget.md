# Reverse itineraries and the missing mod-3 class sharpen the Collatz band count

On [Banthia's stated period and trajectory inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), any nontrivial positive cycle has at least **122,188,716,651,998 distinct odd sites at or above twice its minimum**. This is a shape restriction; it does not discard a period without an additional condition or prove convergence.

The [one-cut itinerary theorem](https://github.com/eliottcassidy2000/math/blob/77620f366456995418f293ae616bf219ba478200/research/collatz-one-cut-dyadic-itinerary-population-budget.md) spends the band's width on forward words. Instead spend it on the **image** of each word and exclude the one residue class mod 3 that can never enter a cycle. The two primes play different roles: parity supplies the readout lattice and the missing ternary class makes that lattice sparse.

## Image-lattice count

Let I=[m,2m), n be the number of cycle sites in it, e the number of edges exiting, and r a nonnegative integer. On real I, use the two increasing affine branches that divide 3x+1 by 2 or 4 to stay in I. The branch images are disjoint, so the r-step extension is injective and has at most r+1 half-open itinerary pieces. The **images** of those pieces under r steps are disjoint intervals in I, and their total length is at most m.

Fix one itinerary with total halving exponent A and affine numerator offset C. Its source x and terminal y satisfy `2^A y=3^r x+C`. All integer terminal solutions are in one residue class mod 3^r. Restricting to odd terminals puts them in one class mod 2·3^r. Across consecutive points of that candidate progression, the inferred integer source advances by 2^(A+1). Exactly one in every three such sources is divisible by 3, impossible for a cycle site (every actual odd image is nonzero mod 3). Thus if the terminal interval has length L, its candidate progression has fewer than 1+L/(2·3^r) points, of which at most two thirds rounded up survive. It contributes fewer than `4/3+L/3^(r+1)` possible terminal sites. Summing the lengths of the image pieces once gives a total of <4(r+1)/3 + m/3^(r+1).

Among the n sites in I, at most er have an entry among their previous r edges. The number of entries equals the number of exits, by cyclic conservation. Every remaining site is the terminal of a wholly in-band word, so

    n < er + 4(r+1)/3 + m/3^(r+1).

The residue-class deletion is valid also when source parity or intermediate integrality further excludes points; we used only necessary conditions. This is the same distinction between named forward residues and marked inverse receipts as in the [signed parity-residue archive](https://github.com/eliottcassidy2000/math/commit/246ccb871fdd758b81bd749a8e9014a75e50051c).

## Period checks and all longer periods

Use [the low-domino reciprocal estimate](https://github.com/eliottcassidy2000/math/blob/6e810eacae2687cb22a9f8630183e685fc9b0bd3/research/heraclitus-collatz-110-return-runs-reciprocal-gap-budget.md), `m < (3k/4−s/12+1/1000)/(3Δ)`, where Δ=h log 2−k log 3 and s=k−n. Plug this into the preceding inequality and use e≤s. The replay uses integer rational bounds for Δ and tries r=0,…,100. The 447-period minimum is at the shortest period with r=33. All listed periods require at least 2.683% high odd sites.

Beyond 200 quadrillion ordinary steps, h/k<8/5 gives k>7.6·10^16. [Simons–de Weger, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10) gives the Rhin estimate, hence m<(k/3)exp(13.3(0.5+log k)). Choose r=ceil(13.3(0.5+log k)/1.09), so m/3^(r+1)<k/9. The image budget yields
`s > 8k/[9(r+1)]−4/3`.
The upper bound `r+1 ≤ 2+13.3(0.5+log k)/1.09` divided by k decreases beyond K₀=7.6·10^16. At K₀ it is less than 485/K₀ using log K₀<39. Consequently these unlisted periods require more than 139 trillion high sites and cannot reduce the quoted global minimum.

```javascript
const S=10n**65n;
function logI(d){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*d**(2n*j+1n));const den=141n*d**139n*(d*d-1n);return [x,x+70n+(2n*S+den-1n)/den]}
const [lo2,hi2]=logI(3n),[lo3,hi3]=logI(2n);
const p=766512153894657n,q=483615324366283n,P=6815479227973696n,Q=4300088629776831n,N=P+Q,M=p+q,cap=200000000000000000n;
let best=null,fraction=null,count=0,first=[]
for(let u=1n;N*u<=cap;u++)for(let v=0n;N*u+M*v<=cap;v++){
 const k=Q*u+q*v,h=P*u+p*v,z=N*u+M*v,D=h*lo2-k*hi3,Dhi=h*hi2-k*lo3;
 if(D<=0n){if(Dhi>=0n)throw Error('sign precision');continue}
 let low=0n,which=0n;
 for(let r=0n;r<=100n;r++){
  const E=3n**(r+2n)*D;
  const a=12000n*(r+1n)*E-1000n*S;
  const b=(12000n*k-16000n*(r+1n))*E-(9000n*k+12n)*S;
  if(a>0n&&b>=0n&&b/a+1n>low){low=b/a+1n;which=r;}
 }
 if(best===null||low<best[1])best=[z,low,which];
 if(fraction===null||low*fraction[2]<fraction[1]*k)fraction=[z,low,k,which];
 if(z<2n*N)first.push([z,low,which]);count++;
}
if(count!==447)throw Error(count);
return JSON.parse(JSON.stringify({count,best,fraction,first},(_,v)=>typeof v==='bigint'?v.toString():v));
```
