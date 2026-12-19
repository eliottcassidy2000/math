# Nested mirror tournaments: the mod-128 law and asymptotic uniformity

This continues [Gauss's nested seam recurrence](https://github.com/eliottcassidy2000/math/blob/7b8a025fe7c5808b920bb162c51cad29035705d4/research/gauss-chan-pak-mirror-binary-spectrum-full-count-recurrence.md). It prices **full** Hamilton-path counts, not the mirror-fixed count. Let b_j be the j-th seam switch starting from the inside, with j=1 at the second-innermost pair. There are m−1 switches on m pairs. Let H_m denote the full count and F_m(k) the ordered path-cover polynomial, with F_1(k)=k². Write F_m(k)=P_m(k²).

## Exact residue

Let e_j=F_j(2), the full-count increment made available by the next switch. Then

    H_m = 1 + Σ_(j<m) b_j e_j
    e₁ = 4,
    e₂ = 16(1+b₁),
    e₃ ≡ 64(1+b₁) + 16 b₂(2+4b₁)                   (mod 128),
    e_j ≡ 64(j−2)b_(j−2)
           +16 b_(j−1)[j−1+4b₁(j−2)]                 (mod 128), j≥4.

In particular mod 32 the first higher bit is a parity of disjoint adjacent products, not a function of a fixed inner prefix. For example, after an arbitrarily long all-zero prefix choose any even j≥4, switch b_(j−1)=b_j=1 and leave other switches zero. It changes H by 16 mod 32 relative to the all-zero board.

To prove the formula, Gauss's recurrence gives e_j=4e_(j−1)+2b_(j−1)(P_(j−1)(9)−P_(j−1)(1)). Taylor expansion of the integer polynomial at 1 implies the difference is 8P'_(j−1)(1) mod 64. Every P_r is x^r mod 4 by the odd-binomial observation. This first gives e_j≡16(j−1)b_(j−1) mod 64 for j≥3, since e_(j−1) is already divisible by 16. For the refinement, on x^r the derivative at 1 of the extra operator is (r+1)2^(2r−1) by summing the odd binomial coefficients and their indices. It vanishes mod 8 for r≥2, and at r=1 it is 4. All nonleading coefficients are multiples of 4, so for a wrapper after the second pair the extra derivative contributes zero mod 8. Multiplication by x adds H_r to the derivative, and H_r≡1+4b₁ mod 8 for r≥2. Starting with P'_2(1)=2+4b₁ gives P'_r(1)≡r+4b₁(r−1) mod 8. Substitute into the recurrence.

## Sharp finite coverage and random switching

The only possible residues remain the two classes 1 and 5 mod 16. The replay checks that all eight lifts of 1 to mod 128 appear first at m=7, and all eight lifts of 5 first at m=8. Both inventories persist by appending a zero switch, which leaves H unchanged.

There is moreover quantitative uniformity **conditional on b₁** when all later switches are independent fair bits. Normalize the residue to K=(H_m−1−4b₁)/16 mod 8. For j=10,18,26,… with j+2≤m−1 reserve the two-bit pair (b_(j−1),b_j). Expose all bits outside these pairs. A pair is isolated if b_(j−3),b_(j−2),b_(j+1),b_(j+2) all vanish. Only terms at distance at most two can involve the pair; for an isolated pair its sole contribution to K is b_(j−1)b_j, with coefficient 1 mod 8 because j≡2 mod 8. No term connects different reserved pairs. The isolation events are independent with probability 1/16. Each isolated pair contributes an independent Bernoulli(1/4) residue. The nontrivial Fourier coefficient magnitudes are therefore bounded by θ^L, where L is the number of reserved pairs and θ=(15+|3/4+exp(2πi/8)/4|)/16<1. Fourier inversion bounds total variation from the uniform law on the corresponding eight residues by (7/2)θ^L.

This is a strong distribution statement within a restricted construction; it still says nothing about the missing 3 mod 4 full-count class or arbitrary exact integer realization.

## Replay

The two implementations agree for all 32,766 switch words through 15 pairs. The displayed early residue inventories certify the sharp coverage thresholds.

```js
function full(m,mask){
 let f=Array.from({length:m+2},(_,k)=>BigInt(k*k));
 for(let j=0;j<m-1;j++)f=f.slice(0,-1).map((x,k)=>BigInt(k*k)*x+((mask>>j&1)&&k?BigInt(k)*(f[k+1]-f[k-1]):0n));
 return f[1];
}
function predicted(m,s){
 const b=j=>s>>(j-1)&1;let h=1+4*b(1);
 if(m>=3)h+=16*b(2)*(1+b(1));
 if(m>=4)h+=b(3)*(64*(1+b(1))+16*b(2)*(2+4*b(1)));
 for(let j=4;j<m;j++)h+=b(j)*(64*(j-2)*b(j-2)+16*b(j-1)*(j-1+4*b(1)*(j-2)));
 return h%128;
}
let counts=[];for(let m=2;m<=15;m++){
 const x=[new Set(),new Set()];
 for(let s=0;s<1<<(m-1);s++){let a=predicted(m,s);if(full(m,s)%128n!==BigInt(a))throw Error([m,s,a]);x[s&1].add(a);}
 counts.push([m,...x.map(t=>[...t].sort((a,b)=>a-b))]);
}
console.log(counts.slice(0,9));
```
