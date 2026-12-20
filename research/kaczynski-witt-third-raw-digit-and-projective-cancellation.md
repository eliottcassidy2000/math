# The third raw Witt digit and the projective comparison

Extend [Gauss's second raw digit](https://github.com/eliottcassidy2000/math/blob/ab1707dcb613e89db06186a31ea399feab3ba90e/research/gauss-witt-newton-odd-phase-second-digit.md), using the notation and delay estimates in [the all-depth quadratic isolation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/169e78bd66b77c4e45cb880b83bc5b7f358fd494/research/gauss-project11-witt-odd-cross-copy-first-correction-all-depths.md). For odd p, m=p−1 and u=r+m, let δ and δ_r be the limiting and finite aligned contrasts of any two distinct named scalar copies, r≥1. Then

    δ_r/δ ≡ 1 + κ p^u  (mod p^(u+3)),
    κ = −1                           for p≥5,
    κ = −1 − 9/2 + 3·1[r=1]           for p=3.

Here 1/2 denotes the p-adic unit, and κ is read modulo p³. The third raw digit is thus a ternary logarithmic effect at **every** depth, separate from the shallow missing delay at r=1.

## Estimates

Work on an adjacent contrast with J=v_p(δ)=v_p(ΔL); the resulting common κ telescopes for arbitrary pairs. In the pivot ghost equation the h=1 correction is p^m times a power of the h=1 normalized pre-pivot unit. That preceding unit is 1 mod p^(2m): the first nontrivial term of the normalized ghost recursion one step earlier has factor p^(2m), and every earlier normalized contribution has exponent (h+1)(p^h−1)≥2m. All h≥2 contributions to the pivot have exponents h(p^h−1)>m+2. Consequently its value is 1−p^m modulo p^(m+3). Taking the logarithm gives L≡−p^m mod p^(m+3) if p≥5, and L≡−9−81/2 mod 3^5 at p=3. The adjacent-error bound v_p(δ+ΔL)≥J+m² from the second-digit argument lets us replace −ΔL by δ in the quadratic mismatch −p^r Δ(L²)/2 to precision J+u+3.

For the exponential cubic term, Δ(L³) has valuation at least J+2m+v_p(3), by expanding (L+ΔL)^3 and using J≥3m+1. The cubic forcing therefore costs at least J+2u. Terms of degree k≥4 cost at least J+(k−1)u−v_p(k!), which is ≥J+u+3. For shared pre-pivot terms the bound relative to J is h p^(r+h)−m h(h+1)/2−h. This is ≥r+m+3: its smallest slack is zero at p=3, r=h=1, and the slack increases in r, h and p. For the unshared term h=a+1≥2 the bound is h(p^(r+h)−1)−r−J with J=m h(h+1)/2+h−1, larger than the required r+m+3. In matched delays, both estimates used in the earlier isolation have margin at least m(p^s−1)−s≥3 over J+u. Thus all these terms vanish at the new precision.

For missing delays, the bound m(p^s−1)≥u+3 holds for s≥r except p=3, r=s=1. In that chart X/9≡1 mod 9, both from the logarithm and from the fixed-point corrections starting at valuation 5. Hence the omitted term contributes +X²δ≡+81δ mod 3^(J+6); the other two terms of Δ(X³/3) have valuation ≥J+6. This yields the formula.

## Two comparisons in the same named frame

For each normalized Newton column j, factor the common (1+κp^u)^j from the finite column. The residual entries agree with the limiting column modulo p^(u+3), without reselecting any row or endpoint. In particular v_p(j)=2 gives first raw change at u+2 with residue −j/p²; v_p(j)≥3 makes the whole column invisible through that digit. Indeed the quadratic product term has valuation 2u+v_p(j) when p divides j, and each higher term has valuation ≥ku+v_p(j)−v_p(k).

For any four distinct named copies, take a cross ratio written as a ratio of two products of two contrasts. The ratio of the finite and limiting cross ratios is 1 modulo p^(u+3), even when the four individual contrasts have different valuations, or the cross ratio itself is not a unit. This compares a marked projective observable, in addition to the marked lattice comparison. The four-endpoint cancellation does not bound the common global lattice height.

Atlas imports: **A01** keeps the same normalized Newton basis; **A03** separates residue-tree ordering from the extra digit; **A06** distinguishes cancellation on the four-edge comparison from any global cost estimate. The normalized determinant of a selected minor cannot be inferred merely from entrywise congruence if the limiting minor itself has further cancellation.

## Modular replay

280 adjacent tests over seven odd primes, five copy pairs and eight depths.

```js
console.log((()=>{
const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z}
function v(a,p){if(!a)return Infinity;let n=0;while(a%p===0n){a/=p;n++}return n}
function chart(p,a,R,K){const out=[];for(let i=0;i<=a+R;i++){let d=p**BigInt(i),M=d*p**BigInt(K),z=p**BigInt(a);for(let j=0;j<i;j++)z-=p**BigInt(j)*pow(out[j],p**BigInt(i-j),M);z=mod(z,M);if(z%d)throw Error("Witt");out.push(z/d)}return out}
function log(p,c,K){const Q=p**BigInt(K);return (pow(c,Q,Q*Q)-1n)/Q}
function limit(p,L,K){const Q=p**BigInt(K);let x=0n;for(let i=0;i<K;i++){let y=-L;for(let s=1n;2n*p**s-s<BigInt(K);s++){const q=p**s;y-=pow(x,q,Q*q)/q;}x=mod(y,Q)}return x}
let checks=0,sharp=0,records=[];
for(const p of [3n,5n,7n,11n,13n,17n,19n])for(let a=1;a<=5;a++){
 const J=(Number(p)-1)*(a+1)*(a+2)/2+a,R=8,K=J+R+Number(p)+5;
 const A=chart(p,a,R,K+1),B=chart(p,a+1,R,K+1);
 const L=log(p,A[a],K),M=log(p,B[a+1],K),X=limit(p,L,K),Y=limit(p,M,K);
 for(let r=1;r<=R;r++){
   const e=B[a+1+r]-A[a+r]-(Y-X),w=2n*e+p**BigInt(r)*(M*M-L*L);
   if(v(w,p)<J+r+Number(p))throw Error([p,a,r,v(w,p)].toString());checks++;
   const U=r+Number(p)-1,S=p**BigInt(U),d=Y-X; const T=p**BigInt(J+U), Q=p**5n; const B3=p**3n, kappa=p===3n?-1n+(r===1?3n:0n)-9n*((B3+1n)/2n):-1n; if(v(e-kappa*S*d,p)<J+U+3)throw Error("third digit"); if(v(e+d*S-(p===3n&&r===1?d*p*S:0n),p)<J+U+2)throw Error('second digit');if(v(e,p)!==J+r+Number(p)-1||mod(e/p**BigInt(J+r+Number(p)-1)-(M-L)/p**BigInt(J),p)!==0n)throw Error('digit');sharp++;
 }
 if(false)records.push([Number(p),v(L,p),v(B[2]-A[1],p),v(B[3]-A[2]-(Y-X),p)]);
}
return {checks,sharp,records};
})());
```
