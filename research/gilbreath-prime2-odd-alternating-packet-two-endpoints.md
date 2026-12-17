# Odd alternating clusters also have only two ternary endpoints

The [alternating-packet theorem](https://github.com/eliottcassidy2000/math/blob/558009a84e4013fa9b1d247883994e5bb8031873/research/gilbreath-prime2-periodic-turn-rank-and-ternary-alternating-packet.md) charges rank at most ten to an even cluster and twelve to an odd cluster. In fact the leftover Pascal atom in an odd cluster combines with its adjacent endpoint, so **both cost at most ten**. Under the same anchored finite gap cap and depth cut, this raises the required number of late clusters from 328 to **394**.

Let b(u,k)=binom(u,k) mod 2 (zero for k<0), and A_d(u)=[z^d](1+z)^u/Q(z) with Q(z)=1+z+z². Use the same orientation, after reflection if necessary, as in the linked even-packet formula. For 2n+1 alternating turns starting at age m, put D=m+2n−2. The first 2n turns give A_D(x+n)+A_(m−2)(x); the leftover turn is b(x+n,D+1). Their sum is
```
A_(D+1)(x+n+2) + A_(m−2)(x).
```
Indeed over F₂, (1+z)²=Q(z)+z, so A_(D+1)(u+2)=b(u,D+1)+A_D(u). This is valid for all integer u, including negative u, and for n=0 with the empty even packet interpreted as zero. Both endpoints still share the same denominator, so the cited two-endpoint rank bound 3 deg(Q)+4=10 applies unchanged, including after the high-digit projection.

The original accounting leaves at least 6144−3·735−4=3935 rank to free clusters strictly after depth 16,777,215. Dividing by ten and rounding up gives 394. This is a necessary pattern within a prospective finite-collar failure, not an exclusion on the primes.

```js
const b=(x,k)=>k<0?0:Number((BigInt(x)&BigInt(k))===BigInt(k));
function A(x,k){
 let v=0;for(let j=0;j<=k;j++)if((k-j)%3!==2)v^=b(x,j);return v;
}
for(let m=1;m<=15;m++)for(let n=0;n<=12;n++)for(let x=-35;x<=35;x++){
 let v=0;for(let j=0;j<=2*n;j++)v^=b(x+Math.ceil(j/2),m+j-1);
 if(v!==(A(x+n+2,m+2*n-1)^A(x,m-2)))throw Error([m,n,x]);
}
if(Math.ceil((6144-3*735-4)/10)!==394)throw Error("tariff");
```
