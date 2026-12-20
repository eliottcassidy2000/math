# Exact scalar modulus for every odd Frobenius degree

For traces in 4ℤ, the [mod-128 scalar transport and mod-256 obstruction](https://github.com/eliottcassidy2000/math/blob/ff079a85c6127f6df9d3a9c37c05b25eeb79a3b3/research/weil-paley-mod32-offset-odd-descent-and-prime-power-audit.md) have an exact all-degree version. For odd q, every odd d≥3 has largest scalar modulus
```
2^H,   H = ν₂(d²−1)+4.
```
A canonical odd scalar is L=D_d(4)/4. At the very next modulus the complete defect is a single indicator:
```
D_d(x) ≡ L x + 2^H · 1[x ≡ 8 (mod 16)]   (mod 2^(H+1)),   x∈4ℤ.
```
So the bit found in the [mod-256 affine-residual example](https://github.com/eliottcassidy2000/math/blob/4f16b7e75ea724ef01f684ab90b0943a3448b1f0/research/hardy-paley-mod32-odd-extension-transport.md) reappears at the first failing precision for *all* odd degrees. The exceptional d=1 is exactly linear.

## Proof

Write D_d(X)=Σ_j c_j X^(2j+1). The Dickson recurrence D_0=2, D_1=X, D_(n+1)=XD_n−qD_(n−1) gives the usual coefficient of X^(d−2r) as d/(d−r)·binom(d−r,r)·(−q)^r (or check this expression directly in the recurrence). Setting r=(d−1)/2−j and rearranging gives
```
c_j = d · (−q)^((d−1)/2−j) · ∏_(i=1)^j [d²−(2i−1)²]
      / (4^j (2j+1)!).
```
In particular c_0 is odd and ν₂(c_1)=ν₂(d²−1)−3. Every difference of two odd squares is divisible by eight, so for j≥2,
```
ν₂(c_j) ≥ ν₂(c_1) + j − ν₂((2j+1)!).
```
At x=4t, subtract Lx; this cancels the linear term and replaces each higher power by 4^(2j+1)(t^(2j+1)−t). The parenthesized expression is even, and ν₂((2j+1)!)≤2j, so every term for j≥2 has valuation at least ν₂(c_1)+3j+3≥H+2. The cubic term is c_1·64·(t³−t), with valuation at least H and its H-th bit equal to one precisely when t≡2 mod 4. This proves the formula. Taking t=1 fixes any proposed common scalar modulo 2^(H−1) if it were to work mod 2^(H+1); taking t=2 then makes the discrepancy exactly 2^H, which that choice cannot remove. Thus no better common scalar exists.

The obstructing values 4 and 8 are actual split cubic traces over F_19, for parameters 3 and 12, respectively, so for that field the sharpness is not merely a statement about the lattice of admissible residues. This transports local trace congruences, not global rank.

## Integer replay

```js
function D(q,d,x){let a=2n,b=x;for(let j=1;j<d;j++)[a,b]=[b,x*b-q*a];return b;}
function v2(n){if(n===0n)return Infinity;let s=0;while(!(n&1n)){s++;n>>=1n;}return s;}
let n=0;
for(const q of [3n,7n,19n,79n,243n])for(let d=3;d<129;d+=2){
 const h=v2(BigInt(d)*BigInt(d)-1n)+4,K=1n<<BigInt(h),L=D(q,d,4n)/4n;
 for(let t=-16;t<=16;t++){
  const x=4n*BigInt(t),r=D(q,d,x)-L*x;
  if((r&(2n*K-1n))!==(((t&3)===2)?K:0n))throw Error("sharp bit");n++;
 }
 if(v2(D(q,d,8n)-2n*D(q,d,4n))!==h)throw Error("cutoff");
}
console.log(n);
```
