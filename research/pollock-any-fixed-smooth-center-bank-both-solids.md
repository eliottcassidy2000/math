# No finite smooth-center bank repairs both corner families

[Euler](https://github.com/eliottcassidy2000/math/blob/5cc94e499fa5069e110103a235a0dc125d8c7291/research/euler-pollock-fixed-smooth-center-bank-obstruction.md) rules out any finite bank of allowed center primes omitting 137 on the fixed intercept 48. Allowing the offset intercept to depend on the bank removes that exception. **For every finite set S of allowed center primes, there are infinitely many powers of two a and represented near-corner norms for which neither solid target can be repaired by an S-smooth center in the 1:3 chart.** The two targets come from the same represented but nonpositive packet; the argument rules out the bank for either independently.

Use [Shannon's free wall-distance parameter](https://github.com/eliottcassidy2000/math/blob/aa43986cc09ade62a8a2b3c8b618c191a00b80c6/research/shannon-pollock-integral-gaps-every-slope-every-center.md). Fix an even negative s, set r=12−9s and C=r²+3s². Then C≡0 mod 12 and C>144. At any sufficiently large a, (x,y)=(a−r,3a−s) represents Q=28a²−24a+C on the same-parity lattice. No packet at a is positive: any positive corner with the same defect D=24a−C has L=r'+9s' ≤ D/a < 24 from D≥aL, hence finitely many pairs independent of a. At sufficiently large a an affine equality would require L=12 and r'²+3s'²=C, but the positive pairs on that slope have r'²+3s'²≤144.

Three times the tetrahedral and octahedral targets are 4aF_T(a) and 4aF_O(a), respectively, where
```
F_T(a)=28a²−18a+3C/4−1
F_O(a)=112a²−72a+3C+2.
```
For each p in S above 3, choose s mod p such that both F_T(4) and F_O(4) are nonzero mod p. Viewed as polynomials in s, both are nonzero quadratics except at 7, where their linear coefficients are nonzero. Thus they exclude at most four residues and never exhaust p≥5. CRT combines those choices with s even, and then s can be made negative. Keep the selected s fixed. Take arbitrarily large powers of two a with exponent 2 modulo the lcm of 6 and all orders ord_p(2) for p in S above 3. Then a≡4 mod 9 and mod all these p. Since C≡0 mod 12, F_T(a)≡6 mod 9 and F_O(a)≡3 mod 9. The only odd prime from S dividing either scaled target is therefore 3 to exponent at most one.

An S-smooth candidate must divide the corresponding scaled target, because the scaled height in the chart is divisible by its center. For large a, all b≤a−1 fail the upper height ceiling and all b≥2a fail the lower height floor (compare the coefficients at a and at 2a; for b=a−1 the margin has positive quadratic leading term). The old b=a fails the corner test. The only possible remaining S-smooth center in (a,2a) is b=3a/2, even if 2 or 3 is absent from S and would already rule it out. Its required norms are
```
Q'_T=(35a²−144a+6C+4)/9,
Q'_O=(35a²−144a+6C−2)/9.
```
The first numerator is 6 mod 9, so Q'_T is not integral. The second is 0 mod 9 but 2 mod 4, hence Q'_O≡2 mod 4, impossible for a same-parity norm. This proves both exclusions. Neither the result nor the auxiliary constant C excludes unrestricted choices of replacement centers.

## Exact arithmetic spot checks
```js
for(const S of [[5,7,11,13,137],[5,7,37,137],[17,19,73,137]]){
 const T=(a,C)=>28n*a*a-18n*a+3n*C/4n-1n;
 const O=(a,C)=>112n*a*a-72n*a+3n*C+2n;
 let s=-2n,C;
 for(;;s-=2n){const r=12n-9n*s;C=r*r+3n*s*s;
  if(S.every(p=>T(4n,C)%BigInt(p)&&O(4n,C)%BigInt(p)))break;}
 for(const a of [4n,256n,16384n]){
  const b=3n*a/2n;
  if(T(a,C)%9n!==6n||O(a,C)%9n!==3n||
     (4n*a*T(a,C)/b-28n*b*b+4n)*3n!==35n*a*a-144n*a+6n*C+4n||
     (4n*a*O(a,C)/b-112n*b*b-8n)*3n!==4n*(35n*a*a-144n*a+6n*C-2n))
    throw Error("identity or residue");
 }
}
```
