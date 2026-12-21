# First surviving digits of the self-converse gluing difference

[Euler's two-rail gluing](https://github.com/eliottcassidy2000/math/blob/bab1c6f867ce405c76c215bb33b7f61b33330e9d/research/euler-self-converse-tournament-two-rail-gluing.md) compares the self-converse class counts s(2m+1) and s(2m). The cancellation can be sharpened: the first surviving diagram is a repeat of the singleton cycle, not a large or unknown tournament. Let C_j(m) count unordered **distinct, pairwise-coprime odd** j-tuples with sum m.

* For odd m≥3, the difference s(2m+1)−2s(2m) has **exact valuation m+3**. Divide by that power of two. For m≥5 the result is 3(m−2)+2C₃(m) modulo 4. At m=3 the normalized difference is one.
* For even m≥6, the difference s(2m+1)−4s(2m) is divisible by **2^(m+9)**, two bits more than the original modulus. After dividing, the residue modulo 4 is
```
3(m−3) φ(m−2)/2 + 2 + 2C₄(m).
```
Thus the valuation is exactly m+9 iff φ(m−2)/2 is odd. For m≥8 this is exactly m−2=2p^a with p≡3 mod 4. At m=6 it is also exact.

## Extracting the first two digits

In the [Harary–Palmer self-converse count](https://doi.org/10.1112/S0025579300003910) in Euler's odd-partition chart, the two rails use 2^(2E+εk)/z, where E=(m−k)/2+Σgcd(a,b), k is the cycle count, and z=∏a^m_a m_a!. The difference includes an extra (2^k−2) for odd m, or (2^k−4) for even m. The smallest k cancels exactly. For k≥5 on the odd rail, or k≥6 on the even rail, the bounds Σgcd≥k(k−1)/2 and v₂(z)≤k−1 show that these summands vanish at the two quoted output digits.

On the odd rail k=3 gives exponent m+3 before multiplication by 6 for pairwise coprime entries. Three distinct coprime parts contribute 6/z≡2 after division. The tuple (1,1,m−2) contributes 3/(m−2)≡3(m−2), which is odd. At m=3 the denominator is 3!, giving one. A repeated part ≥3 or an off-diagonal gcd≥3 adds at least four numerator bits and does not survive.

On the even rail k=4 gives exponent m+8 before multiplication by 12. Three cases:
* Four distinct pairwise coprime parts contribute 2 per type after division.
* The types (1,1,a,b) with coprime a<b, a+b=m−2 each have odd normalized contribution: 3/(ab) if a>1, and 1/b if a=1 (the latter factorial is 3!, not 2!). Since ab≡m−3 mod 4 and each odd residue is its own inverse, summing gives 3(m−3)φ(m−2)/2 and a correction of −2/(m−3)≡2 from the a=1 type.
* Any additional common divisor ≥3 adds at least four powers of two. A repeated part ≥3 can cost at most two denominator bits in a four-cycle partition with at least two distinct parts (patterns 2+2, 3+1, 2+1+1); even the 2+2 pattern vanishes at the target digits. Four equal parts also vanish for m≥6, since all six gcd weights are ≥3.

This explains why a plain count of relative phases misses the first digit unless the multiplicity factorial of the repeated unit cycle is retained. The comparison is about the self-converse part of the metagraph, not every integer term of A000568. Exhaustive odd-partition replay through half-order 55:
```js

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const F=[1n];for(let i=1;i<=55;i++)F.push(F.at(-1)*BigInt(i));
function exact(n){let z=0n;
 const t=n%2?2n:4n;
 function f(m,l,d,e,a){if(!m){z+=F[n]/d*(1n<<BigInt(2*e))*((1n<<BigInt(a.length))-t);return;}
  for(let j=l;j<=m;j+=2){const k=a.filter(x=>x===j).length;f(m-j,j,d*BigInt(j*(k+1)),e+(j-1)/2+a.reduce((u,v)=>u+gcd(v,j),0),[...a,j]);}}
 f(n,1,1n,0,[]);return z/F[n];
}
function coprime(n,k,m=1,a=[]){if(!k)return +(n===0);let z=0;for(let j=m;k*j<=n;j+=2)if(a.every(x=>gcd(x,j)===1))z+=coprime(n-j,k-1,j+2,[...a,j]);return z;}
for(let m=3;m<=55;m++)if(m%2||m>=6){let w=exact(m),b=BigInt(m+(m%2?3:9));if(w%(1n<<b))throw Error("precision "+m);
 let e=m===3?1:m%2?3*(m-2)+2*coprime(m,3):3*(m-3)*coprime(m-2,2)+2+2*coprime(m,4);
 if((w>>b)%4n!==BigInt(e%4))throw Error("residue "+m);
}

```
