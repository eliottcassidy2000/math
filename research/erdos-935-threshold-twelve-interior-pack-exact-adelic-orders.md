# Erdős 935: exact adelic site orders for the threshold-12 interior optimum

For three consecutive positive sites, assign the singleton remainder menus {1}, {5}, {8} from the [interior overlap calculation](https://github.com/eliottcassidy2000/math/blob/41084f8073d4aa261595c52dbd39f0ca3cda777d/research/erdos-935-overlapping-channel-interior-load-and-finite-arrangement.md). Take unit discarded cofactors, so the exact allowable shapes are
```
A = a^12 b^13,     B = c^12 d^17,     C = e^12 f^20,
```
with b,d,f squarefree. Unlike the [threshold-15 anchor example](https://github.com/eliottcassidy2000/math/blob/a941351f9f7e8661b8370fb007f7e5e4b50b71b1/research/weil-erdos935-fifteen-shared-remainder-adelic-realization.md), exactly **four of six orders** pass all local tests: C may be middle or right, never left. In each passing order all three nonzero remainders can even be forced at distinct named primes. No positive integral realization is asserted.

## The obstruction and the surviving 2-adic orders

Every even value in any of the three families has valuation at least 12. A three-site block with even endpoints has one endpoint congruent to 2 mod 4, so necessarily only the middle site is even. The C site is always a fourth power since C=(e³f⁵)^4. If C is at either endpoint it is odd, hence C≡1 mod 16. At the left endpoint the middle would then be 2 mod 16, a contradiction. If C is at the right, the middle can be even with the correct exponent: take it exactly 2^s, where s=13 for A and s=17 for B. Then C=1+2^s lies in the fourth powers of the 2-adic units (their image is 1+16Z₂), so choose f=1 and take e a suitable 2-adic twelfth root as well: the image of the twelfth-power map on odd 2-adic units is exactly the same. The left site 2^s−1 is odd. It admits the required unit representation because gcd(12,13)=gcd(12,17)=1. If C is in the middle, choose C=2^20 via e=1,f=2, and both neighbors are odd units with their required representations.

This argument also gives a general caution for extending the comparison examples to four sites: **four consecutive integers can never all be r-full for any r≥2**. One has exact 2-valuation one, so any threshold-r four-consecutive-site realization must discard that factor at its owning site. This excludes the unit-discard specialization only, not bounded nonunit discard.

## Other places and forcing each remainder

At odd p choose C=p^20. The other two sites differ from C by ±1 or ±2 and are units. A and B admit every local unit by the same coprime-exponent Bézout argument. More generally, for local units the image of the C shape is exactly the fourth powers, since gcd(12,20)=4.

To force A at a prime of its own take A=73^13; to force B take B=89^17, at its own prime. At either of these primes all of ±1,±2 are fourth powers in the residue field (direct replay below), so the unit at C has a fourth root by Hensel, and hence admits its required unit representation. At p=3 choose C=3^20. These independent local choices force the three exact nonzero remainders. CRT assembles any finite-precision list, including enough digits to read the marked valuations, but does not constrain the new primes in the resulting positive integer. In particular it does not prove that the exact comparison exponent is attained by actual nearby integers.

```js
for(const p of [73,89]){
 const R=new Set(Array.from({length:p-1},(_,i)=>Number(BigInt(i+1)**4n%BigInt(p))));
 if(![1,2,p-1,p-2].every(x=>R.has(x)))throw Error("named prime");
}
```
