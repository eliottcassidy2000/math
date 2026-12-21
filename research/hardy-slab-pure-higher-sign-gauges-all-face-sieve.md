# An all-face arithmetic sieve for higher Boolean Johnson layers

Combine [the Pascal parity ceiling](https://github.com/eliottcassidy2000/math/blob/b3d11d2e464e0a9b596eacc366f26a9018e15f91/research/hardy-odd-hypersimplex-boolean-gauge-pascal-ceiling.md), [Neményi's shifted spectral transfer](https://github.com/eliottcassidy2000/math/blob/4f8e27da07e109df274a6887c67bb29e985aeb96/research/nemenyi-slabs-shifted-face-spectral-degree-cutoff.md), and [Littlewood's 2-adic indicator test](https://github.com/eliottcassidy2000/math/blob/24dd7ac333f4a25b9fedf2c0fed39de349c4f9c2/research/littlewood-shifted-two-adic-face-higher-boolean-gauge-cutoffs.md). The last test need not exclude one more label than it includes. Testing *every* face with fewer than d fixed labels yields stricter finite lists in higher degree.

An odd-half-weight m pure degree-d Boolean sign can occur only in the following surviving half-weights after these filters:

| d | m |
|---:|---|
| 5 | 7, 15 |
| 7 | 7, 11, 15 |
| 9 | 13, 15 |
| 11 | 13, 15, 21 |
| 13 | 15, 23 |
| 15 | 15, 23 |

None of these entries is an existence claim. The known cubic resolution is independent. In particular the unrestricted-face check excludes degree 13 at m=25 and degree 15 at m=25,27,29, even though they pass the Pascal and shifted spectral stage.

## General face formula

Let f be pure degree d>0 with f∈{−1,1} on the m-of-2m slice and put G=(1+f)/2. By the integral Bier-basis result used in the cited papers, G has an integral polynomial of degree at most d. Fix i<d labels, exactly a to one and the others to zero. The face indicator has degree i, so E[f|face]=0 and E[G|face]=1/2. The free row has t=m−a selected among N=2m−i. The average of an r-variable squarefree monomial is (t)_r/(N)_r, or zero if r>t. If for every 1≤r≤min(d,t) this rational number is 2-adically integral, E[G|face] would be integral too, a contradiction. Nothing requires N=2t−1.

A particularly transparent new exclusion is the **47-name face**: at m=25,27,29, set respectively 3,7,11 labels to zero. Then N=47 and t=m. When r≤15, v₂((47)_r)=v₂(r!), because the last four binary digits of 47 are all ones, and v₂(47−j)=v₂(j+1) for 0≤j<15. Hence every one of these normalized monomial means is 2-adically integral: (t)_r is always divisible by r!. The same construction with N=23 rules out m=13, d=7 (already within Littlewood's resulting list). More generally a face of size N≡−1 mod 2^k with d<2^k gives the obstruction whenever it is reachable by fixing fewer than d coordinates. In these examples it is a face read, not the parity of a single prime or a comparison of the real eigenspaces.

## Exact sieve replay

The candidate universe uses the normalized-face bound at a=0: odd m divides the odd part of lcm(1,…,2d). The Pascal stage uses the binary length of m. Then apply the shifted spectral product test for 0≤a<d and the general 2-adic face test. Including the prime two in the spectral stage is harmless: the traced square is congruent to one, which makes the small-slice vector a unit even if ±1 are not its only possible values modulo a power of two. The entries shown also agree when that optional spectral check is omitted.

```js
function factor(n){
  let f=[];
  for(let p=2;p*p<=n;p++)if(n%p===0){
    let q=1;while(n%p===0){n/=p;q*=p;}f.push([p,q]);
  }
  if(n>1)f.push([n,n]); return f;
}
function v2(x){let v=0;while(x%2===0){v++;x/=2;}return v;}
function face(m,d){
  for(let i=0;i<d;i++)for(let a=0;a<=i;a++){
    let t=m-a,N=2*m-i,v=0,ok=true;
    for(let j=0;j<Math.min(d,t);j++){
      v+=v2(t-j)-v2(N-j);
      if(v<0){ok=false;break;}
    }
    if(ok)return true;
  }
  return false;
}
function scan(d){
  let V=[1];
  for(let p=3;p<=2*d;p+=2)if(factor(p)[0][0]===p){
    const U=V.slice();
    for(let q=p;q<=2*d;q*=p)V.push(...U.map(m=>m*q));
  }
  return V.filter(m=>{
    if(m<d||d>2*m+1-2**(Math.floor(Math.log2(m))+1))return false;
    for(let a=0;a<d;a++)for(const [p,q] of factor(m-a))if(p!==2&&q>2*d){
      let M=1;while(q/M>2*d)M*=p;
      let z=1n;for(let j=0;j<=a;j++)z*=BigInt(d-j)*BigInt(2*m+1-d-j);
      if(z%BigInt(M))return false;
    }
    return !face(m,d);
  }).sort((x,y)=>x-y);
}
for(const [d,ans] of [[5,[7,15]],[7,[7,11,15]],[9,[13,15]],
                       [11,[13,15,21]],[13,[15,23]],[15,[15,23]]])
  if(JSON.stringify(scan(d))!==JSON.stringify(ans))throw Error(d);
```

Testing all faces gives an arithmetic sieve, not a proof that the remaining sign vectors exist, and makes no assertion about primes or the integer Gilbreath wall.
