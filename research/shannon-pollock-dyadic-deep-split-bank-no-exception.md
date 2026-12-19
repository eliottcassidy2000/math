# Two inert norm tests remove the 37 exception for dyadic centers

Strengthen [the simultaneous deep-split and smooth-bank obstruction](https://github.com/eliottcassidy2000/math/blob/b3cfd7f2b8f5a3e7fa41b8722242895e26d9cebc/research/shannon-pollock-deep-split-smooth-center-simultaneous.md). For every finite set S of allowed center primes and every split-prime modulus M, infinitely many dyadic centers a have one represented corner norm divisible by M whose tetrahedral and octahedral quartet targets admit no S-smooth repair in the split-center chart. The intercept depends on the requested bank and modulus. No exception at 37 is needed.

Follow the preceding theorem, except that when 37 is shared by S and M require Q≡0 mod 37² as well (retain any higher prescribed depth), with a≡4 modulo that power. Then v_37(F_T)=1, since F_T=7a²+3Q/4−1≡111 mod 37², while F_O≡450 is a 37-adic unit. All primes >3 in S other than 37 remain units in both target factors. Impose the two further old-center residues a≡4 mod 17² and mod 11², and wall-distance residues s≡8 mod 17² and s≡3 mod 11². They are compatible with all old-norm conditions because 17 and 11 are inert, and they also make both target factors units at their respective primes if those primes are in S. CRT still permits choosing s even and negative and a arbitrarily large and dyadic.

As before, the height window leaves only a<b<2a for a genuine repair. The tetrahedral target now allows at most three S-smooth candidates: b=3a/2,37a/32,111a/64. Indeed the odd part of an eligible b must divide 3·37, and for each odd part the open dyadic factor-2 window contains at most one choice. The octahedral target adds no candidates. The old 3a/2 tests are unchanged.

For tetrahedra write b=ma/2^k; then
```
Q'/4 = (2^k F_T/m − 7b² + 1)/3.
```
At (m,k)=(37,5), the mod 17² conditions force this to be 34 mod 289. At (m,k)=(111,6), the mod 11² conditions force it to be 55 mod 121. These are exact valuation-one obstructions for an Eisenstein norm, which at an inert prime necessarily has even valuation (reduction forces both coordinates to be divisible by the prime). This eliminates both added candidates. The two mod checks, with simultaneous unit checks, can be replayed by:
```js
for(const [m,k,p,s,want] of [[37,5,17,8,34],[111,6,11,3,55]]) {
 const q=p*p, mod=x=>(x%q+q)%q;
 const inv=x=>{for(let t=1;t<q;t++)if(mod(x*t)===1)return t;throw Error("unit")};
 const C=(12-9*s)**2+3*s*s, F=375+3*C*inv(4), O=1506+3*C;
 const b=mod(4*m*inv(2**k));
 if(!((F%p)&&(O%p)&&mod((2**k*F*inv(m)-7*b*b+1)*inv(3))===want))
   throw Error("inert gate");
}
```

This is simultaneous compatibility of all split depths with two fixed inert receipts. It does not exclude unrestricted replacement centers or fifth summands.
