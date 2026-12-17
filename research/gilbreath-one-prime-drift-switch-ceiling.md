# Sharp two-offset switch ceiling from one prime guard

This extends the [finite-drift palette bound](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md) and the [two-offset 3/5 switch table](https://github.com/eliottcassidy2000/math/blob/24c87d67649a0800d4c92dbd7fc1bc645e2f74d0/research/gilbreath-two-offset-wheel-sharp-switch-budgets.md). It is an upper bound for actual marked primes with prescribed drift, exact for the **one-guard model** only.

Let marked primes be a+jS+e_j for consecutive block indices with integer S>0 and e_j one of two integer offsets e₀,e₁. Suppose all these primes exceed the chosen prime q∤S, and the offset changes at most R times. If the offsets coincide mod q, every qth index loses both choices, so there are at most q−1 indices. Otherwise let d∈{1,…,q−1} be the residue of (e₀−e₁)S⁻¹ mod q. The exact maximum in the mod-q model is

    q·floor((R+2)/2) + [R odd]·max(d,q−d) − 1.

Indeed, the two forbidden residues each force the other offset. Those forced marks alternate periodically with directed distances d,q−d. An interval containing t forced marks needs exactly max(0,t−1) changes: they are necessary, and holding each forced choice until the next forced mark attains this in the one-guard model. Thus an optimal interval can start just after a forced mark and end just before the (R+2)nd following forced mark. Its length is the sum of R+2 successive directed distances minus one. If R is odd the longer distance occurs one extra time in the better phase. This is a ceiling for real prime marks because a multiple of q exceeding q is not prime; extra guards may cut it further.

For any finite number of offsets, the basic inequality is number of marked boundaries ≤(R+1)(q−1): each constant-offset block loses every qth boundary. For actual prime marks in the specified drift class, take the smallest odd q∤S (provided the primes exceed it). This is O(log(2S)) by the prime number theorem, independently of the number of offsets. Combining with the palette bound gives the minimum of O((R+1)log(2S)) and O_k((log(2S))^k). The stronger two-offset formula quantifies the extra gain from retaining the ordering of guard residues. For odd S, real-prime oddness can require extra switching; the bound does not assume that surviving residues alone realize consecutive primes.

A useful comparison is the [Mondrian deletion phase test](https://github.com/eliottcassidy2000/math/blob/6269caf335ecdf4a33e344b4e8b5e81314f2bc9a/research/mondrian-valuation-deletion-adjacency-all-primes-and-depths.md): keeping the two named distances controls an extremum that the residue density misses. For prime runs the missing input remains a bound on actual accumulated drift or its switches. There is no unrestricted prime-gap or Gilbreath claim here.

```js
function brute(q,d,R){
 let best=0;
 for(let s=0;s<q;s++){
   let x=0,y=0;
   for(let j=0;j<q*(R+3);j++){
     const r=(s+j)%q;
     const a=r===0?Infinity:Math.min(x,y+1);
     const b=r===d?Infinity:Math.min(y,x+1);
     x=a;y=b;
     if(Math.min(x,y)>R)break;
     best=Math.max(best,j+1);
   }
 }
 return best;
}
for(const q of [3,5,7,11,13,17,19])for(let d=1;d<q;d++)for(let R=0;R<=12;R++){
 const f=Math.floor((R+2)/2)*q+((R+2)%2?Math.max(d,q-d):0)-1;
 if(brute(q,d,R)!==f)throw Error([q,d,R,f]);
}
```
