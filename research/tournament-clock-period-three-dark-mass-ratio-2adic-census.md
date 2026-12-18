# An exact 2-adic census for the period-three inverse mass ladder

Work with the [three-phase motifs](https://github.com/eliottcassidy2000/math/blob/5f4d11d7e1e58ad4012029f6e7c867912dfcc3dd/research/tournament-clock-period-three-all-phase-dark-mass-ratio-ladder.md) of successive lengths (2,2,2+3h_i), and the normalized recurrence x_(j+1)=(2−λ m_j)x_j−x_(j−1). Set g=gcd_i(h_i+2). Unlike the real cosine test, the following keeps exact integral congruence depths. It specializes the [marked ideal approach](https://github.com/eliottcassidy2000/math/blob/dc9eef444a33ba9ab32b099103e08a30a15ba927/research/hardy-dark-pole-full-phase-gcd-two-ideal.md) to an explicit family with counts over all masses and all spectral parameters.

## Integral reduction

Over any commutative coefficient ring the ideal of the marked coordinates, including the right endpoint, is
```
(2−λm_0, 2−λm_1, S_g(2−λm_2)),
S_0(c)=0, S_1(c)=1, S_(n+1)(c)=c S_n(c)−S_(n−1)(c).
```
Indeed the mark ideal equals the ideal of the Dirichlet continuants of the successive blocks. In the quotient by the marks, the coordinate following each marked zero is a unit: every state is unimodular because the determinant-one transfers transport (0,1). Thus the actual value at the end of a block is a unit times that block's normalized Dirichlet value. The converse follows inductively from the Dirichlet starts. The first two block continuants are 2−λm_1 and 2−λm_0. Modulo those two, the third block in each motif has continuant (−1)^h S_(h+2)(c), c=2−λm_2, by the continuant recurrence of the real calculation, which is an integral polynomial identity. The identity S_(a−b)=S_a S_(b+1)−S_(a+1) S_b for a≥b gives the Euclidean reduction of their ideal, and S_g divides each S_(h_i+2) by the same recurrence, giving equality.

## Two-adic loss

Let e=v₂(g), and use infinity for the valuation of zero. For integer c the valuation is exactly:
```
c even, g even:       v₂(c)+e−1
c odd, 3 divides g:  v₂(c²−1)+e
all other cases:      0.
```
To see the first branch, write g=2^e b with b odd. Use T_n(z+z⁻¹)=z^n+z⁻ⁿ, so S_(2n)=S_n T_n and T_(2n)=T_n²−2. At even c, S_b(c) is odd and T_b(c) is c times an odd integer (the quotient has odd constant term, namely ±b, and is a polynomial in c²). All subsequent doubled T values are 2 mod 4. If c is odd, S_n(c) mod 2 has period three. At n=3b, S_(3b)(c)=S_3(c)S_b(T_3(c)), and T_3(c)=c(c²−3) has valuation exactly one. Apply the even-argument formula or the odd-index parity test to obtain the second branch. These composition identities follow in the formal Laurent variable z, hence as polynomial identities.

## Exact number of passing mass/pole tuples

For k≥2 work modulo 2^k and count each distinct residue tuple (m_0,m_1,m_2,λ) once. Put
```
E = 0 if g is odd; otherwise 2^min(k−1,e−1).
O = 0 if 3 does not divide g; otherwise 2^min(k−1,e+2).
```
These count respectively the even and odd choices of c passing S_g(c)=0. The odd formula uses the fact that c²=1 mod 2^r has four roots if r≥3 and otherwise every odd class passes. The exact tuple count is

    2^(k−1) (5E + O).

For each odd λ, the first two masses are fixed and the third maps bijectively to c: each of the 2^(k−1) odd λ allows E+O choices. For λ of valuation one, two lifts are available for each of the first two masses and c is even with two lifts for the third. The 2^(k−2) such λ contribute 2^(k−1)·4E. No λ divisible by four can satisfy λ m_0=2. In particular for g=6 and k≥4, E=1 and O=8, so the exact count is **13·2^(k−1)**. Changing g to 2 removes the odd branch entirely. This is a count of residues with λ included, not of distinct mass triples or of real dark-pole states.

## Exact replay

```js
const v2=x=>{if(!x)return Infinity;let z=0;for(;x%2n===0n;x/=2n)z++;return z;};
function S(n,c){let a=0n,b=1n;for(let i=0;i<n;i++)[a,b]=[b,c*b-a];return a;}
function predicted(n,c){const e=v2(BigInt(n));if(c%2n===0n)return n%2?v2(1n):v2(c)+e-1;
 return n%3?0:v2(c*c-1n)+e;}
function count(k,g){const e=v2(BigInt(g)),E=g%2?0:2**Math.min(k-1,e-1),
O=g%3?0:2**Math.min(k-1,e+2);return 2**(k-1)*(5*E+O);}
for(let c=-128;c<=128;c++)for(let n=1;n<=240;n++)
 if(v2(S(n,BigInt(c)))!==predicted(n,BigInt(c)))throw Error('valuation '+[n,c]);
function physical(q,m,l,hs){let x=0,y=1,j=0;
 for(const h of hs)for(const len of [2,2,2+3*h]){
  for(let k=0;k<len;k++){j++;[x,y]=[y,((2-l*m[j%3])*y-x)%q];}
  if(x%q!==0)return false;
 }
 return true;
}
for(let k=2;k<=4;k++)for(let g=1;g<=16;g++){
 const q=2**k,hs=g===1?[0,1]:[g-2,2*g-2];let ct=0;
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let l=0;l<q;l++)ct+=+physical(q,[a,b,c],l,hs);
 if(ct!==count(k,g))throw Error('count '+[k,g,ct,count(k,g)]);
}
console.log('61,680 exact valuation tests; 48 complete physical residue censuses');
```

## Extension to all odd material periods

[The all-odd real ladder](https://github.com/eliottcassidy2000/math/blob/b0fcd6f96eb1bdc848c2a2401b20784d057b83ea/research/tournament-clock-sparse-defects-and-full-phase-motifs.md) uses p−1 gaps of two followed by one gap of 2+ph. Its proof is integral as well: the short gaps impose 2−λm_j=0 in all but one phase; each intervening string of p−1 zero-coefficient updates contributes the scalar (−1)^((p−1)/2). The long-gap continuants are therefore S_(h+2)(c) up to a sign, and the same g, E and O apply to the one remaining coefficient. With all p mass variables and λ counted, the exact number of passing tuples is now

    2^(k−1) ((1+2^(p−1)) E + O),     k≥2.

For an odd λ nothing changes: every short-gap mass is fixed. For each valuation-one λ each of the p−1 fixed short-gap masses has two lifts, and the last mass also has two lifts over each passing even c. Multiplying by 2^(k−2) choices of λ gives the formula. The modulus counts are taken over all residue representatives; no equality of the actual positive masses is required for the lifts to pass.
