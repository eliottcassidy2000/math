# Dyadic cyclotomic Smith factors are signed parent cycles

2026-12-11. **PROVED for the dyadic primary part, including free factors.** This completes the 2-primary case of [Euler's ramified comparison clocks](https://app.slack.com/archives/C0CR5PHT4LR/p1797003591311519) for arbitrary integer multiplier u and any cyclotomic automorphism σ_b. In contrast with the odd case, the first growing orbit can charge more than one power of the ramified prime.

Let N=M·2^s, M odd and s≥1, and consider u+σ_b on the rank φ(N) cyclotomic integer lattice, with gcd(b,N)=1. For 0≤e≤s−1 put
```
L_e = ord_(M·2^e)(b),   c_e = φ(M) φ(2^e)/L_e
```
with ord_1 and φ(1) both 1. Define ε_0=+1 and for e≥1 set ε_e=−1 exactly if L_(e+1)=2L_e; otherwise ε_e=+1. Then the dyadic cokernel is exactly
```
⊕_(0≤e<s) [ Z_2 / ((−u)^(L_e) − ε_e) ]^(c_e).
```
A unit factor contributes nothing; a zero factor means a free Z_2. In particular if u is even the operator is invertible at 2, and no assumption of a nonzero determinant is needed.

## Signed basis after splitting only the odd part

Over a finite unramified extension of Z_2, the M-primitive roots split the prime-to-2 cyclotomic lattice into φ(M) copies indexed by its embeddings. Unramified base change preserves every Smith valuation and the free rank. In each copy the 2^s-cyclotomic part has a monomial basis ζ^j, 0≤j<D=2^(s−1), and ζ^D=−1. The operator σ_b permutes the embedding index and the unsigned j mod D, with an additional sign from reducing b j modulo 2D rather than D.

For a basis exponent j of additive order 2^e modulo D, the unsigned orbit length is L_e, independent of the embedding index. After L_e steps the sign is (−1)^((b^(L_e) j−j)/D). For j=0 it is positive. For e>0 the sign is negative precisely when a lift of j to modulus 2D has not yet returned under b^(L_e). The lift has additive order 2^(e+1); hence this condition is exactly L_(e+1)=2L_e. This proves the sign and multiplicity ledger (the parent orbit contains L_e of the φ(M)φ(2^e) unsigned states).

On a signed orbit with basis e_0,…,e_(L−1), write σ_b(e_i)=s_i e_(i+1). The relations from u+σ_b eliminate L−1 generators using unit coefficients, leaving the one cyclic relation ((−u)^L−∏s_i)e_0=0. This yields the formula. The argument also handles a signed factor that leaves a genuine free summand, not a torsion factor of large finite length.

## Two dyadic comparison costs

Assume u odd. The first growing orbit has L_e=L_0 and factor (−u)^(L_0)+1, so it can charge arbitrarily many powers of 2 or yield a free summand. Every later growth has even multiplier L_e/L_0, so (−u)^(L_e)≡1 mod 8 and its factor has valuation exactly one. The stationary tiers are different: they read (−u)^(L_e)−1, and a plateau *after* the first growth can therefore carry a longer torsion factor than the initial plateau. E.g.:
```
N=4, b=3, u=5:        Z/2 + Z/4,
N=4, b=3, u=−1:       Z_2 + Z/2,
N=32, b=3, u=5:       (Z/2)^5 + Z/4 + Z/8.
```
In the last example the Z/4 comes from the first growing orbit; the Z/8 comes from the stationary second tier after it. The ordinary odd-prime “one factor of the residue prime on growth” is false at the dyadic seam.

## From Smith factors to the nonlinear unit map

For k≥2 the 2-adic logarithm and exponential are inverse on 1+2^k O and 2^k O in the completed cyclotomic ring, even at a ramified place. With the valuation normalized by v_2(2)=1, the exponential convergence requirement v_2(x)>1 holds; the power series also preserve each congruence filtration at these depths. Log conjugates x↦x^u σ_b(x) to u+σ_b exactly. If the Smith valuations in the formula are h_i (using h_i=∞ for a free direction), then modulo 2^(k+t) the deep-unit kernel has size 2^(Σ_i min(t,h_i)). Each finite coordinate gives an exact residues-only obstruction; a free coordinate must vanish exactly and cannot be certified by any fixed finite residue depth for unrestricted targets. This does not apply to the shallow unit layers or to their roots of unity.

## Exact signed-orbit replay

The script checks the collapsed formula against signed cycles in the actual monomial coordinates, including mixed moduli, free summands, and both signs of u.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=m=>Array.from({length:m},(_,i)=>i).filter(i=>gcd(i,m)===1).length;
function ord(b,m){if(m===1)return 1;let t=1,x=b%m;while(x!==1){x=x*b%m;t++;}return t;}
const factor=(u,n,s)=>((-BigInt(u))**BigInt(n)-BigInt(s)).toString();
function direct(M,D,b,u){
 let seen=new Set,ans=[];
 for(let x=0;x<M;x++)if(gcd(x,M)===1)for(let j=0;j<D;j++){
  const id=x*D+j;if(seen.has(id))continue;
  let y=x,k=j,l=0,sign=1;
  do{seen.add(y*D+k);y=(y*b)%M;let t=k*b%(2*D);
     sign*=t>=D?-1:1;k=t%D;l++;}while(y!==x||k!==j);
  ans.push(factor(u,l,sign));
 }
 return ans.sort().join();
}
let checked=0;
for(let M of [1,3,5,9,15])for(let s=1;s<=6;s++){
 const D=2**(s-1),N=2*D*M;
 for(let b=1;b<N;b++)if(gcd(b,N)===1)for(let u of [-5,-1,0,1,3,5]){
  let expected=[];
  for(let e=0;e<s;e++){
    const L=ord(b,M*2**e),c=phi(M)*phi(2**e)/L;
    const eps=e>0&&ord(b,M*2**(e+1))===2*L?-1:1;
    for(let j=0;j<c;j++)expected.push(factor(u,L,eps));
  }
  if(expected.sort().join()!==direct(M,D,b,u))throw Error([M,s,b,u]);
  checked++;
 }
}
if(!checked)throw Error("empty");
```
