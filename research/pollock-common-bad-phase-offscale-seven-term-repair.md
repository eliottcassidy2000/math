# An explicit off-scale center repairs the common bad Pollock phase

The [mixed smooth center torus](https://github.com/eliottcassidy2000/math/blob/2c035de497e953a56b7be9239c218f62542b176a/research/pollock-mixed-smooth-center-common-torus-certificate.md) proves that near centers can all fail on the same three-root phase. Here is a targeted **actual seven-octahedral repair** of that phase, and the exact first dyadic exponent in a natural finite-residue search for it.

Put A=3^s and let N/A³ tend to 16, with N in the shared dyadic class zero. Consider fixed ratios m=2^a 3^b A for a≥0 and integer b. As in the torus test, take the three normalized common ternary roots in a small neighborhood of the zero triple. Any radius admissible for three squares has Q mod 8 in {0,1,2,3,4,5,6}. We keep all seven residues in the exclusion search; a surviving radius in {1,2,3,5,6} also has 4∤Q and suits the sufficient large-core test. Then:
- no such center with a≤40 has a physical singleton at the limiting zero triple, for **any** b;
- at **a=41, b=−28**, the choice Q≡5 mod 8 gives r/m→30 and Q/m²→**2.5596679…**, strictly in (0,3).

Consequently this center supplies actual **seven distinct positive** octahedral summands for an open set of the marked three-root torus around zero. The [large-core square-box theorem](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md) applies since Q→∞ with 4∤Q. The congruence and height margins survive in a neighborhood of zero, so equidistribution supplies a positive relative density in that phase. This is a targeted repair, not coverage of all phases. The exponent-41 threshold is for this specific phase and common-center reflected chart, not for arbitrary representations.

## The retained phase explains the discrete repair addresses

Fix q in {0,1,2,3,4,5,6}. The physical singleton must satisfy
```
O(r) ≡ N−6O(m)−4m q mod 32m.
```
The dyadic part is B_i=2^(a+5), the three-root period is D_i=3^(s+b+1), and B_iD_i=96m. Let c be the unique dyadic residue of the singleton. At a zero parent phase its limiting singleton fraction is k/B_i with k≡c D_i⁻¹ mod B_i. Since N≡0 mod B_i, use 6O(m)=(4m²+2)m. The required c has valuation a+1 because O is a 2-adic permutation preserving valuations. For a≥1 its cubic term vanishes mod B_i, so
```
c ≡ −3(4m²+2+4q)m mod B_i.
```
For a=0 the term 2c³ is 16 modulo 32, giving a further correction −16. Inserting m=2^aD_i/3 and reducing the odd unit yields the exact limiting ratio
```
r/m = 3·[(A_a−4q) mod 32],     A_0=−22, A_1=−18, A_a=−2 (a≥2).
```
The seven possible port addresses are therefore far off scale; the obstruction is not a shortage of 3-adic roots.

For the real chart to work at the limiting zero triple, x=N/m³=16·2^(−3a)3^(−3b) must fall between 4+(2/3)(r/m)³ and 16+(2/3)(r/m)³. Compare these inequalities by integer arithmetic. For a≤41, b≥0 gives x≤16, below every window. For b≤−40, x>500000, above every window. The remaining finite test finds only the pair above; its x is 18014.23867…, between 18004 and 18016. Since 18004 is the pair baseline plus the singleton cube, Q/m²=(x−18004)/4. The endpoints are strict, so interior perturbation costs no admissibility.

This is the difference between a degree-three local star and a global proof: the three reflected directions do their job once a physical singleton and radius are available. The dyadic register says how far the center must move to supply that radius. Compare the [paired Châtelet denominator spectrum](https://github.com/eliottcassidy2000/math/blob/2ac7555a7351772fc107d4ddce82ab330535f197/research/pollock-paired-chatelet-denominator-spectrum.md) for a separate place where retaining one valuation, rather than just a quadratic total, changes the allowed positive lifts.

```js
const mod=(x,m)=>(x%m+m)%m;
const out=[];
for(let a=0;a<=41;a++)for(let b=-40;b<0;b++)for(const q of [0,1,2,3,4,5,6]){
 const r=BigInt(3*mod((a===0?-22:a===1?-18:-2)-4*q,32));
 const L=4n+2n*r**3n/3n, H=L+12n, x=16n*3n**BigInt(-3*b), y=2n**BigInt(3*a);
 if(x>=L*y&&x<=H*y)out.push([a,b,q,Number(r),L*y<x&&x<H*y]);
}
if(16n*3n**120n<=500000n*2n**123n||JSON.stringify(out)!=="[[41,-28,5,30,true]]")throw Error(JSON.stringify(out));
```
