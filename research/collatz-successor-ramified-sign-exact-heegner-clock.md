# The ramified sign test is an exact exponent clock

The [182 sign comparison at 163](https://github.com/eliottcassidy2000/math/blob/2c958454844e824fbe57d46f03d39233c1f077a9/research/erdos-collatz-182-ramified-163-Heegner-local-comparison.md) and [146 wrong-sign exclusion](https://github.com/eliottcassidy2000/math/blob/bf97969931c7abd0dc69551aebf06e3e9e23827e/research/riemann-collatz-146-four-wrong-norm-signs.md) give opposite mechanisms. The distinction extends to every depth on three explicit progressions, without factoring the fields.

Write D_c=(2^c+3)/7 and N_c=(47·2^c+253)/63, and restrict to c=2 mod 36, the main rail of the exponent sieve. From 9N_c=47D_c+16, any odd ramified p≡3 mod 4 dividing D_c forces +N_c as the only possible norm sign. This identity works even at p=7. The odd valuation also rules out norm −1.

| p | c=c₀+Lt on this rail | D_c/p mod p | unique exceptional first digit of t |
|---:|---|---|---:|
| 7 | 38+252t | 5+6t | 5 |
| 139 | 110+828t | 5+42t | 76 |
| 163 | 182+324t | 52+59t | 82 |

These are each the complete branches where the named p divides D_c on this rail. Use periods 21 mod 49, 138 mod 139, and 162 mod 163, respectively. The residue slopes in the table follow from the binomial expansion; all are nonzero.

## Every higher digit, not just first-order ramification

On each row, t↦D_c/p is a p-adic isometry on Z_p: for t≠s, the valuation of the difference is v_p(t−s). For p=139,163, v_p(2^L−1)=1; for p=7 it is 2, and the extra divisor of 7 in the definition of D_c cancels it. Apply the lifting-the-exponent formula to (2^L)^(t−s)−1 and pass to the p-adic completion. The map is bijective at every depth because it is distance preserving on the finite residue ring. Consequently there is a unique marked root τ_p and
     
    v_p(D_c) = 1+v_p(t−τ_p).

Odd valuation occurs on the nested even-depth shells around τ_p, with relative density p/(p+1) within the indicated progression. And on each even-depth shell exactly half the units match Q_p(sqrt(−p)): after division by the odd power of p, the negative of the residual unit must be a square. Thus that local Heegner match has relative density p/[2(p+1)]. The dyadic comparison also matches −139 and −163 because both are 5 mod 8, whereas −7 is 1 mod 8. These compare the specified *local* fields, not their real global extensions.

There is a literal simultaneous check. The three progressions intersect in c=10874 mod 52164. At c=480350, the three normalized residues are (3,40,122). All three valuations are one, and the signs of the latter two units give the local matches to −139 at 139 and −163 at 163 in the same real norm field, also at 2. This persists on an infinite smaller progression by keeping these digits. It separates the named sign obstructions from an infinite choice of ideal targets, not a negative or positive solution for c=182. The certified positive norm still has to exist on the same global ideal and then satisfy its pins.

```js
const pow=(a,n,m)=>{let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z;};
for(const [p,c,L,b,a,h] of [[7n,38n,252n,5n,6n,2n],[139n,110n,828n,5n,42n,1n],[163n,182n,324n,52n,59n,1n]]){
 const Q=p**h,M=Q*p, inv=p===7n?1n:pow(7n,p-2n,p);
 const f=n=>{const x=(pow(2n,n,M)+3n)%M;if(x%Q)throw Error(n);return x/Q*inv%p};
 if(f(c)!==b||(f(c+L)-b+p)%p!==a||(pow(2n,L,M)-1n)%Q!==0n||pow(2n,L,M)===1n)throw Error(p);
 const want=p===7n?3n:p===139n?40n:122n;
 if(f(480350n)!==want||(p!==7n&&pow(p-want,(p-1n)/2n,p)!==1n))throw Error("joint");
}
```
