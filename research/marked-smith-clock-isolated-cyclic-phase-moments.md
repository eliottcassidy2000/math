# Isolate a chosen phase of a Smith-clock moment

Extend the [period-three single-field construction](https://github.com/eliottcassidy2000/math/blob/3226b6021d3d8eb244f71edba23e268e759b1741/research/marked-smith-clock-arbitrary-order-single-number-field.md). Fix a cycle length L≥3, moment m≥2, and a named phase pair ±s mod L, with 1≤s≤floor(L/2). For odd m exclude the self-opposite phase s=L/2 when L is even. There are two orders in **one number field**, with the same primitive integral mark, that agree at every other finite prime and at the selected prime have:

* equal centered moments up to m−1 at every power;
* different m-th moments exactly at phases ±s, with opposite signs for odd m and equal signs for even m;
* identical full Smith spectra at phase zero.

This asserts equality at other nonzero phases only through moment m. The parity rule at the center is unavoidable for cyclic blocks: the complementary window has the negative centered exponent, so its odd moment is zero when it has the same length.

## Legal blocks and cancellation within a block family

Use any prime p≡1 mod L and x with x^L=p^(LB). Choose a strictly increasing nonnegative integer baseline w₁,…,w_L of total LB and with gaps greater than 4m. For the small perturbations v below, each vector w+i v, i=0,…,m, remains increasing and has the same total. Its weights define an order with basis x^k/p^(w₁+⋯+w_k), k=0,…,L−1, using the perturbed prefix sums. To see closure, for i+j≤L compare the first length-i weight sum with the length-i segment starting at j. For i+j≥L compare the length-(L−j) segment ending at i with the final length-(L−j) segment. Both comparisons follow from increasing weights; the second uses x^L=p^(LB) on wrap.

Multiplication by x is a weighted cyclic permutation. Thus for an exponent k≡r mod L the centered Smith exponents are sums over the L cyclic windows of r consecutive weights minus rB. In a signed finite-difference family, give the profile at parameter i multiplicity (−1)^(m−i) binom(m,i). Lower moments vanish by polynomial degree. The m-th signed defect is m! times the sum of m-th powers of window sums of v itself. This is independent of the baseline even though the *actual Smith entries* depend on it.

## Even selector: two spikes and a second difference

At distance d, put one spike +1 and another −1 around the cycle. A length-r window sees just one of the spikes in exactly 2 min(r,L−r,d) cases for 0≤d≤floor(L/2); the others have perturbation zero. For even m this gives the defect 2m! min(r,L−r,d). Treat d=0 as the zero perturbation. For s<floor(L/2), the combination of distances s−1,s,s+1 with weights −1,2,−1 selects exactly min(r,L−r)=s. For the maximal s, the first difference of distances s,s−1 does the same.

## Odd selector: three spikes and a first difference

Let h=floor(L/2). Put spikes 1,1,−2 at positions 0,1,d with 2≤d≤h if L is even and 2≤d≤h+1 if L is odd. Put T=2+(−2)^m (nonzero). For odd m each singleton contributes its own power; a pair minus its two singleton contributions is −T; the triple correction beyond singles and pairs is 2T. For 1≤r≤h, the pair incidence counts are (r−1)₊,(r−(d−1))₊,(r−d)₊, and the triple count is (r−d)₊. When L is odd and d=h+1, the last distance wraps to h but its positive part is still zero. Hence the signed read before multiplying by m! is
```
T [r−(r−1)₊−(r−d+1)₊+(r−d)₊] = T · 1[r<d].
```
At opposite phases the sign reverses, by the complementary windows. Taking the d=s+1 step minus d=s selects the phase s and its opposite with opposite sign. The d=1 step means zero. For even L the self-opposite step is never requested.

The window counts use starts in the cyclic array: a short interval of length r can contain the two extremes at distance d in (r−d)₊ starts, and if it does then it contains the middle spike. Where the longer arc could tie the shorter one, r≤h means neither arc fits. This establishes the selectors independently of finite checks.

## One field and exact replay

Each signed family has net block count zero. Put positive multiplicities in one order and negative ones in the other over the same split local algebra. Apply the same [separation and Eisenstein approximation](https://github.com/eliottcassidy2000/math/blob/3226b6021d3d8eb244f71edba23e268e759b1741/research/marked-smith-clock-arbitrary-order-single-number-field.md#descent-to-one-number-field-with-a-primitive-mark): shift each block by a distinct multiple of p^H with H>LB. Since p^H/x belongs to p times both orders, this multiplies the mark by an order unit and preserves every power. Match the separated local roots by a sufficiently close Eisenstein polynomial at a second prime, then glue the two local orders to the same maximal order off p. The power exponents and moment differences survive unchanged. The arbitrary phase mask thus concerns admissible same-field orders, not an identified Project 11 quotient spectrum.

The replay checks 2,015 individual phase tests, including even center phases and odd antipodal sign reversal.

```js
const C=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};

function run(L,m,target){
 const h=Math.floor(L/2),odd=m%2;
 const pulse=(d)=>{const v=Array(L).fill(0);if(d){v[0]=1;v[d]=-1;}return v;};
 const triple=(d)=>{const v=Array(L).fill(0);if(d>=2){v[0]=1;v[1]=1;v[d]=-2;}return v;};
 const fam=odd?[[1,triple(target+1)],[-1,triple(target)]]:target===h?[[1,pulse(h)],[-1,pulse(h-1)]]:[[-1,pulse(target+1)],[2,pulse(target)],[-1,pulse(target-1)]];
 const B=4*m*L,base=Array.from({length:L},(_,k)=>B+4*m*k-2*m*(L-1));
 const all=Array.from({length:L},()=>Array(m+1).fill(0n));
 for(const [a,v] of fam)for(let i=0;i<=m;i++){
   const w=base.map((b,k)=>b+i*v[k]),c=BigInt(a*((m-i)%2?-1:1))*C(m,i);
   if(w.some((b,k)=>b<0||k>0&&w[k-1]>=b)||w.reduce((a,b)=>a+b,0)!==B*L)throw Error("order");
   for(let k=0;k<L;k++){
     let s=0;for(let r=0;r<L;s+=w[(k+r++)%L])for(let j=0;j<=m;j++)all[r][j]+=c*BigInt(s-r*B)**BigInt(j);
   }
 }
 let fact=1n;for(let i=1;i<=m;i++)fact*=BigInt(i);
 const amp=odd?(2n+(-2n)**BigInt(m))*fact:2n*fact;
 for(let r=0;r<L;r++){const x=all[r],want=r===target?amp:r===L-target?(odd?-amp:amp):0n;
 if(x.slice(0,m).some(y=>y!==0n)||x[m]!==want)throw Error(JSON.stringify([L,m,target,r,String(x[m]),String(want)]));}
}
let checks=0;
for(let L=3;L<=12;L++) for(let m=2;m<=8;m++)for(let s=1;s<=Math.floor((L-m%2)/2);s++){run(L,m,s);checks+=L;}

if(checks!==2015)throw Error(String(checks));
```
