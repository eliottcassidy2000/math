# The first two rows of a 110 ascent admit exact early fresh joins

Put B=8^k m, n=B−5, k≥7, m≡1 mod 8, m>0. Its first two shortcut landings are y₇=3B/2−7 and y₁₀=9B/4−10. The [all-length shadow guard](https://github.com/eliottcassidy2000/math/blob/f53c230ebb2a52498be409c2228fe45d0e5baccb/research/collatz-ascent-all-phase-stable-shadow-coefficient-floors.md) rules out rivals that stay within either negative shadow. Allow fresh input digits, and the exact minimal reverse lengths (over the entire family) become:

| Named landing | Scope | Least reverse length | Inverse tape | Required B |
|---|---|---:|---|---|
| y₇ | any m | 7 | 0011111 | 45 mod 81 |
| y₇ | n divisible by 3 | 10 | 0010111111 | 278 mod 729 |
| y₁₀ | even with n divisible by 3 | 16 | 0000101111111111 | 3695 mod 19683 |

Every tape begins with the even inverse, i.e. the fresh edge. For each k the specified m lie in an infinite positive progression by CRT. These are minima across m, not a claim that each m admits such a short rival. For k=7, m=5617, the original 11,779,702,779 and the smaller 8,273,261,759 first meet at 17,669,554,169, after one and ten shortcuts. The 20-step forward descent is absent for this seed, and 3 divides it; the ordinary odd reverse-at-seed test is blocked, but a lateral test at the first row is not. This appends three legal, named-row probes to the [20-step compiler](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-bidirectional-receipt-compiler-through-twenty.md); it is not an all-seed compiler.

## Shared mark: sharp 23, not two separate existence tests

The shortest possible maximum reverse length for *simultaneous* smaller rivals at the first two rows of the same seed is **23**. A witness bank is

- y₇: 00100011011011011111111 (23), B≡2,883,974 mod 4,782,969;
- y₁₀: 0000101111111110111 (19), B≡49,622 mod 177,147.

The second congruence is the reduction of the first. No pair of reverse words of lengths ≤22 has compatible congruences. The two new arms are distinct: once either one attaches to the old forward path it must use the old incoming edge at the next row, contradicting freshness there. This is the same exact-landing lesson as the [aliquot pairwise fan](https://github.com/eliottcassidy2000/math/blob/79f22f0cceb0b9941b650242918dde5d79d622cf/research/aliquot-prime-core-pairwise-joins-do-not-glue.md), now an exact intersection of named 3-adic cylinders with strict integer height carried alongside.

All the displayed cylinders have 3-free part 2 mod 3 (and valuation either 0 or 2). As 8≡−1 mod 3, each contains infinitely many odd-square parameters m precisely for odd k: units congruent to 1 mod 3 lift as squares through all 3-powers, and the dyadic condition is automatic for odd squares. The listed words do not give a square witness at even k; different words need a separate test. The arithmetic residue condition is not the geometric square-sum edge.

## Exhaustive affine check

Write an inverse word as (AB+C)/D. Appending 0 doubles A,C, appending 1 doubles A and replaces C,D by 2C−D,3D. The only odd denominator is a power of 3. Since 8 divides B, integrality is exactly a single ternary congruence after stripping the 3-power gcd. A legal final lift implies every prefix was legal, since no factor 3 lost earlier can be canceled by later doubling. For slope ≥1, lack of a smaller witness at B=2^21 suffices for the rest of the ray; the replay checks that. A slope <1 and a nonempty ternary cylinder give a positive smaller witness on its large representatives. Compatibility of two such cylinders is checked modulo the smaller modulus.

```js
function scan(z,p,q,L){const B0=2n**21n, good=[];let bank=[[p,-BigInt(z)*q,q,0,""]];for(let l=1;l<=L;l++){let next=[];for(let [a,b,d,h,w] of bank)for(let i=0;i<2;i++){if(l===1&&i)continue;let A=2n*a,C=2n*b-BigInt(i)*d,D=d*(i?3n:1n),H=h+i,W=w+i;let g=3n**BigInt(Math.min(H,z===7?1:2));if(C%g)continue;next.push([A,C,D,H,W]);
if(A*B0+C>=(B0-5n)*D&&A>=D)continue;if(A>=D)throw Error("exceptional slope");const mod=3n**BigInt(Math.max(0,H-(z===7?1:2)));
const inv=(a,m)=>{let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m};
const R=mod===1n?0n:((-C/g*inv((A/g)%mod,mod))%mod+mod)%mod;good.push({l,W,R,mod,H,A,C,D});}bank=next;}return good}
const a=scan(7,3n,2n,23), b=scan(10,9n,4n,23);
if(a[0].l!==7||a.find(i=>i.mod===1n||i.R%3n===2n).l!==10||b[0].l!==16)
  throw Error("incorrect minima");
let best=Infinity;
for(const i of a)for(const j of b){
 const p=i.mod<j.mod?i.mod:j.mod;
 if((i.R-j.R)%p===0n)best=Math.min(best,Math.max(i.l,j.l));
}
if(best!==23)throw Error("incorrect joint minimum");
```
