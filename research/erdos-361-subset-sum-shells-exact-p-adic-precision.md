# Exact p-adic precision for complete-residue subset-sum banks

Two source mechanisms motivate this calculation. [Zhuang–Li–Cai–Yang, arXiv 2612.28414](https://arxiv.org/html/2612.28414v1), proves an asymptotic for Erdős #361 by passing from integer subset-sum avoidance to finite-group constraints with an explicit cutoff. [Matsukawa–Nakano's Lichtenbaum preprint on Hexagon](https://hexagonmath.org/2612.03275v1) compares cohomological indices using congruences at specified precision; in the [scalar criterion](https://hexagonmath.org/api/v1/works/2612.03275v1/source?path=lichtenbaum%2Fsections%2Fcriterion.tex), a valuation strictly below the comparison precision is essential. Neither result implies the other. The exact toy model below gives a subset-sum count where one can compute the first visible digit, and separates finite-group data from integer height. It does not audit the Lichtenbaum proof or strengthen the #361 asymptotic.

## Exact shell contrast and its first visible digit

Take an odd prime p, k≥1, and B≥1. Use a set of distinct positive integers containing exactly B representatives in each residue class mod p^k (for instance [1,Bp^k]). Let N_r count all its subsets whose sum is a specified residue of valuation r, with r=k denoting zero. The count depends only on the residue multiset. Put
```
w = v_p(2^(p−1)−1),    W = w + v_p(B).
```
For every 1≤r<k,
```
N_r−N_(r−1) = (2^(B p^(k−r)) − 2^(B p^(k−r−1))) / p^(k−r),
v_p(N_r−N_(r−1)) = W−1.
```
The last jump N_k−N_(k−1) is 2^B, a p-adic unit. After division by p^(W−1), all interior increments have the same nonzero residue
```
2^B (2^(B(p−1))−1)/p^W mod p.
```
In particular, every two nonzero shells agree modulo p^(W−1); at the next digit they are separated exactly when their shell indices differ mod p. Repetition of a complete *residue block*, realized by distinct integers, delays visibility by v_p(B). At a base-2 Wieferich prime even one block suppresses at least one more digit than an ordinary prime.

**Proof.** The finite Fourier expansion of the subset product is the complete-residue case of [Li and Wan's subset-sum formulas](https://www.math.uci.edu/~dwan/liwan4.pdf#page=10). A character of order p^j evaluates the product to 2^(B p^(k−j)), because ∏(1+ζ^a)=2 over one full odd-order root cycle. The order-p^j characters sum to the Ramanujan coefficient: φ(p^j) if p^j divides the target, −p^(j−1) if exactly p^(j−1) divides it, and zero otherwise. In adjacent nonzero shells only j=r and j=r+1 change; subtracting gives the displayed contrast. For the last jump only j=k changes. For m=k−r≥1, the interior numerator factors as
```
2^(B p^(m−1)) · [(2^(B(p−1)))^(p^(m−1))−1].
```
Binomial lifting yields valuation W+m−1 for the bracket, and its unit digit after stripping that power of p is the same as that of 2^(B(p−1))−1. Since the first factor is 2^B mod p, dividing by p^m proves the precision statements.

## A full modular read can still miss integer avoidance

Let n be odd and let M=Bp^k be odd with M≥3 and (n+1)/2+M≤floor(cn), where 1/2<c<1. An interval of M integers wholly above n/2 inside [1,floor(cn)] avoids n as an integer subset sum: each singleton is below n, each pair already exceeds n. The interval of the same length starting at (n−1)/2 contains the complementary pair ((n−1)/2,(n+1)/2), so it does not avoid n. Both intervals have the very same complete residue multiset and hence exactly the same modular subset-sum counts at every target, not just the same first visible digit. For fixed c this comparison permits M proportional to n along suitable choices. The cutoff is therefore not recoverable from this modular count, even at unlimited coefficient precision. This is why a height restriction must be retained before an extremal cylinder model can carry information back to integers.

## Exact replay

```js
const check=()=>{
const mod=(x,m)=>(x%m+m)%m, vp=(x,p)=>{p=BigInt(p);let v=0;if(!x)throw Error("zero");while(x%p===0n){x/=p;v++}return v;};let checks=0;
for(const p of [3,5,7,11])for(let k=1;p**k<=360;k++)for(const b of [1,2,p]){
 const n=p**k,F=Array(n).fill(0n);F[0]=1n;
 for(let x=1;x<=b*n;x++){const prev=F.slice();for(let z=0;z<n;z++)F[z]+=prev[mod(z-x,n)];}
 const w=vp(2n**BigInt(p-1)-1n,p)+vp(BigInt(b),p);
 for(let r=1;r<k;r++){let d=F[p**r]-F[p**(r-1)];if(vp(d,p)!==w-1)throw Error([p,k,b,r,d]);checks++;}
 if(F[0]-F[p**(k-1)]!==2n**BigInt(b))throw Error("zero jump");
 for(let z=0;z<n;z++){let t=2n**BigInt(b*n);for(let j=1;j<=k;j++){const pj=p**j,pm=pj/p;const c=z%pj===0?pj-pm:z%pm===0?-pm:0;t+=BigInt(c)*2n**BigInt(b*n/pj);}if(t!==BigInt(n)*F[z])throw Error("formula");checks++;}
}
return checks;
};
console.log(check()); // 3198 residue and contrast checks
```
