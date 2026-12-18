# Unrestricted 0110 reverse excursions: a 144-bit fence and a growing cap

The [1,440-step unrestricted inverse test](https://github.com/eliottcassidy2000/math/blob/b89eafda580c9e15d647dfb02653a27cdf2c7738/research/collatz-0110-1440-unrestricted-reverse-excursion-fence.md) had a cap of 2^45 times the marked minimum. Raising this to **2^144** still leaves fewer than **61 in a million** parameter classes unresolved. Over arbitrary depths k even cap **2^(9k/100)** leaves a fraction at most **2(997/1000)^k**. This is a density bound on the named least-gap chart, not a period exclusion.

## Finite frontier

Use m=25339+24576t. The [forward gate](https://github.com/eliottcassidy2000/math/blob/689d07d58e484c6752ae1e7ee0ff96ea1060c2b1/research/collatz-0110-twin-reflection-144-1440-prefix-descent-density.md) leaves t=8s and starts the surviving probe at A=61118+531441s. Its depth-k count divided by 2^(k+3) includes the initial mod-8 test. For reverse prefixes use the unrestricted sum recurrence in the pinned source, also requiring the initial exponent even since m≡1 mod3. A surviving inverse word fixes at most one s residue modulo 3^(k−1) because the slope 196608 has ternary valuation one. CRT combines the two address counts without assuming independence of actual trajectories. At k=1440 the following are upper bounds (rounded outwards):

| reverse cap / m | surviving class fraction |
|---|---:|
| 2^45 | 2.75×10^−46 |
| 2^90 | 7.51×10^−27 |
| 2^120 | 1.50×10^−14 |
| 2^144 | 6.10×10^−5 |
| 2^154 | 0.538 |

The same count exceeds one at 2^155, so 154 is its last informative integer cap exponent. Neither this nor the upper counts are asserted sharp for actual orbits.

## Exponentially growing cap

Put q=76018/25339. Exact rational comparisons give q^63<2^100 and q^200<2^317. A surviving forward prefix of length k has at least (63/100)k−2 odd decisions: A/m<3, and before the first descent each odd step contributes a multiplier at most q/2. A backward history below cap 2^(9k/100) has total exponent at most (67/40)k by telescoping the exact gains 3+1/y_i≤q.

For u=17/10 the binomial weighted sum bounds the forward count divided by its binary modulus by (u²/8)[((1+u)/2)u^(−63/100)]^k. For z=2/5, the reverse generating sum per step over **all positive** exponents is z/(1−z). Divide its k-fold power by z^((67/40)k) and by the ternary modulus 3^(k−1). The resulting reverse bound is 3[(2/9)z^(−67/40)]^k. Multiplying gives the combined base (3/10)(10/17)^(63/100)(5/2)^(67/40), below 997/1000 by raising to the 200th power, and prefactor 3u²/8<2. In particular the parameters with both an indefinitely non-descending forward probe and an infinite backward history in any fixed [m,Cm] have zero natural density, but are not proved absent.

## Exact replay

Use `gate` from the pinned forward source. The following keeps the original strict upper cap, including the +1 terms.

```js
function tall(k,H){
 const C=1n<<BigInt(H); let Q=1n,P=1n,R=1n, lo=0,hi=0,l2=1n,h2=1n, n=[1n];
 for(let j=1;j<=k;j++){
   const prev=lo;Q*=25339n;P*=76018n;R*=3n;
   while(l2<R){lo++;l2*=2n;}
   while(2n*h2*Q<C*P){hi++;h2*=2n;}
   let ptr=prev,c=0n;const out=[];
   for(let s=lo;s<=hi;s++){while(ptr<s&&ptr-prev<n.length){c+=n[ptr-prev];ptr++;}out.push(j===1 && s%2 ? 0n:c);}
   n=out;
 }
 return {lo,hi,n:n.reduce((a,b)=>a+b,0n).toString(),d:(3n**BigInt(k-1)).toString()};
}
const g=gate(1440)[1440];
for(const [H,p,q] of [[45,275n,10n**48n],[90,751n,10n**29n],
 [120,150n,10n**16n],[144,61n,1000000n],[154,538n,1000n]]){
 const s=tall(1440,H);
 if(BigInt(s.n)*BigInt(g.n)*q>=p*BigInt(s.d)*BigInt(g.d)) throw Error("fraction "+H);
}
const s=tall(1440,155);
if(BigInt(s.n)*BigInt(g.n)<=BigInt(s.d)*BigInt(g.d))throw Error("155");
for(const [a,b] of [[63n,100n],[200n,317n]])
 if(76018n**a>=25339n**a*2n**b)throw Error("q bound");
if(3n**200n*10n**126n*5n**335n*1000n**200n>=
   10n**200n*17n**126n*2n**335n*997n**200n)throw Error("tilt");
```
