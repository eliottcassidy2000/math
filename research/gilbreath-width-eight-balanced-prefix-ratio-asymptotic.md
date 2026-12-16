# The coset-balance filter leaves 8!/8^8 of the prefix ratios

For the [full-mask wheel minimum across all width-eight prefix ratios](https://github.com/eliottcassidy2000/math/blob/84f8d114bb9ea179fcd29bcec6ec5e2f78530d6b/research/littlewood-gilbreath-full-wheel-minimum-all-prefix-ratios.md), let p=8m+1 be an eighth-power tiling prime. Let B(p) count normalized ratios c=C/K such that the 17 prefix positions are distinct and the 16 nonzero positions relative to the seam have two representatives in each eighth-power coset. Then

    B(p) = (8!/8^8) p + O(sqrt(p)).

In fact every ordered assignment of colors to the first eight prefix positions has count p/8^8+O(sqrt(p)), after ignoring the common negation which only permutes colors.

The last eight nonzero positions seen backwards from the seam are j(c+5), j=1,…,8, up to sign. For c≠−5 they automatically contribute one per coset by the tiling condition. The remaining eight linear forms in c have coefficients (a,b)

    (16,44), (15,43), (14,43), (13,42),
    (12,42), (11,41), (10,41), (9,40).

Their rational roots are distinct. Only finitely many primes can make two roots coincide or a slope zero. Exclude those primes from the proof and absorb the finite exceptions in the implied constant. Remove O(1) ratios where any two of the sixteen nonzero affine forms agree, where a form vanishes, or where c=−5. All these equations are between different forms.

For an octic character χ, expand each single-color indicator as an average of its eight character powers on nonzero points. The product expansion has one main term p/8^8; every other term is the complete sum of χ applied to a product of powers of the selected forms. A nonzero exponent tuple between 0 and 7 gives a polynomial with a root whose multiplicity is not divisible by eight, so this is not an eighth power. Apply the [Weil character-sum estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) on each term and correct O(1) excluded points. This yields the ordered assignment count with uniform constant. Sum over the 8! assignments with no repeated color. This uses the common seam: treating the sixteen positions as independent would give the wrong main term.

At p=3617,5417,6257,7433,15377,17657 the exact counts are 9,18,10,21,40,46. For p=6257 and 15377 the only nontrivial exponents e with sum_{j=1}^8 j^e=0 mod p are the seven positive multiples of m below p−1, so *all* balanced ratios pass the prime-field power-sum filter there. This is an exact observation about linear screens, not a packing witness at those ratios.

```js
console.log((()=>{
function count(p) {
 const m=(p-1)/8;
 function pw(x,n){let a=1;for(;n;n>>=1,x=x*x%p)if(n&1)a=a*x%p;return a}
 const colors=new Map(Array.from({length:8},(_,i)=>[pw(i+1,m),i]));
 if(colors.size!==8)throw Error("not a tiling prime");
 const cdata=Array.from({length:p},(_,x)=>x?colors.get(pw(x,m)):-1);
 let out=0;
 const a=[44,43,43,42,42,41,41,40,40,35,30,25,20,15,10,5];
 for(let c=0;c<p;c++){
  const f=a.map((b,i)=>((16-i)*c+b)%p);
  if(f.includes(0)||new Set(f).size<16)continue;
  let s=0; for(let i=0;i<8;i++)s|=1<<cdata[f[i]];
  if(s===255)out++;
 }
 return out;
}
return [3617,5417,6257,7433,15377,17657].map(p=>[p,count(p)]);
})());
```
