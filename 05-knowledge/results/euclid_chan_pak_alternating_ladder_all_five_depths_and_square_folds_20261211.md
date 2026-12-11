# The alternating +2 ladder at every power of five: sixteen full disks and four folds

December 11, 2026. The [modulus-five obstruction](https://github.com/eliottcassidy2000/math/blob/27f7cda3335cdec26ec179217134e09173a2ab3b/05-knowledge/results/euclid_chan_pak_alternating_ladder_mod_five_endpoint_obstruction_20261211.md) persists unchanged at *every* five-adic depth. There are also four exact square folds in the underlying length read, analogous as maps (not as mathematical objects) to the current elliptic slope charts.

Let H_s(k) be the lower Hamilton count in the alternating unit-width +2 ladder with 2k+s extra ports (s=0 or 1). For every d≥2 and a,b≥1 the lower-count support modulo 2^d3^a5^b is precisely the odd classes whose reduction modulo 20 is not 5 or 19. The upper endpoints instead miss exactly 1 and 7 mod 20. In either case every permitted residue occurs at arbitrarily large orders. Thus when either endpoint may be used the combined read hits every odd class at these powers. This does not assert actual integer coverage.

## Exact local five-adic charts

Write k=i+10t, i=0,…,9, and F(t)=H_s(i+10t). For the even branch all ten charts are regular; for the odd branch six are regular and the four indices **0,2,5,7** are square folds. A regular chart is an exact scaled isometry onto F(0)+5Z_5. On each critical chart, after subtracting F(0) and dividing 25, the read is equivalent by a bijective isometry of Z_5 to an affine unit multiple of the square map, preserving the full square fiber histogram at each finite precision.

**Newton computation.** In the [closed recurrence formula](https://github.com/eliottcassidy2000/math/blob/795c0a0ede2b68fe1a6945ae8e99a21c250e6b82/05-knowledge/results/euclid_chan_pak_unbounded_alternating_port_unsigned_selector_20261211.md), substituting k=i+10t writes each summand as (A+Bt)(1+z)^t with v₅(z)≥2, v₅(A)≥−3, v₅(B)≥−1. Its Newton coefficient of binom(t,j) is A z^j+B j(1+z)z^(j−1) for j≥1. Thus v₅(D_j)≥2j−3 for j≥2, where D_j is the full coefficient. Exact finite differences at t=0,1,2 give D₁ divisible by 5 and D₂ divisible by 25 on every chart. For the sixteen regular charts D₁/5 is a unit. On the odd branch's i=0,2,5,7, the pairs (D₁/25,D₂/25) mod 5 are respectively (0,4),(1,1),(4,1),(2,4).

For j≥3, 2j−5−v₅(j!)≥1 and tends to infinity. After subtracting F(0) and dividing 25 on a critical chart, all terms of Newton degree at least three therefore give a restricted power series with coefficients divisible by 5. On regular charts divide by 5 instead; all terms of Newton degree at least two have coefficients divisible by 5, giving a unit affine map plus 5 times an integral restricted series. It is an onto isometry. On a critical chart, write the normalized function Y(t)=a t+b binom(t,2)+5 R(t), b a unit. Its derivative is an onto isometry, so it has exactly one zero t*. Expand at t*: Y(t)-Y(t*)=(t-t*)² U(t), U(t)≡b/2 mod5 uniformly in the restricted series coefficients. The square root of U(t)/(b/2) exists with coefficients in 1+5Z_5 for the constant term and 5Z_5 for the others. Multiplying t-t* by this unit gives an onto isometry and gives the exact square normal form. The critical t* residues mod5 are 3,2,4,0 in the same listed order.

## Why no new missing output classes appear

From the mod-five table and the dyadic read, all six permitted residue classes mod 20 on the even branch already have a regular chart. On the odd branch, the four critical charts contribute no new classes mod 20: the six regular charts still give exactly {1,3,9,11,13,15}. Therefore every permitted joint class has a branch and an index i mod 10 with a full five-adic disk. To attain its fifth-power read, pick t modulo 5^(b−1) using the isometry. This fixes k modulo 5^b and parity. The dyadic read already required that same parity, so the higher dyadic parameter modulus 2^(d−1) and all ternary parameter classes combine by CRT. This yields exactly the stated support. The three-fiber ternary read of the even branch remains available when that branch is selected.

## Replay

```js
const result=(()=>{
const C=[[[ -385,54],[-22,9],[478432,3375],[8768,225],[18249057,12250],[21384,175],[73728,49]],[[-445,6],[-10,1],[331066,375],[4284,25],[66378969,12250],[59928,175],[240768,49]]];
const mod=(a,m)=>(a%m+m)%m, p=(b,k,m)=>{let z=1n;while(k){if(k&1n)z=z*b%m;b=b*b%m;k>>=1n;}return z;};
const H=(s,k,n)=>{const L=s?36750n:330750n,m=L*n;const a=p(4n,k,m),b=p(9n,k,m),c=p(16n,k,m),f=[1n,k,a,k*a,b,k*b,c];let x=mod(C[s].reduce((v,[g,h],i)=>v+BigInt(g)*(L/BigInt(h))*f[i],0n),m);if(x%L)throw Error("nonintegral");return x/L;};
let N=0,tab=[];
for(let s=0;s<2;s++)for(let k=0n;k<10n;k++){
 const a=H(s,k,125n),b=H(s,k+10n,125n),c=H(s,k+20n,125n);const x=mod(b-a,125n),y=mod(c-2n*b+a,125n);
 if(x%5n||y%25n)throw Error([s,k]);const special=x%25n===0n;
 if(special!==Boolean(s&&[0n,2n,5n,7n].includes(k))||special&&y===0n)throw Error([s,k,"special"]);tab.push([s,Number(k),Number(a%5n),Number(x),Number(y)]);
 for(let d=1;d<=4;d++){
  let modn=5n**BigInt(d+(special?2:1));const m=Number(5n**BigInt(d)),S=new Map();
  const h0=H(s,k,modn);
  for(let t=0;t<m;t++){const diff=mod(H(s,k+10n*BigInt(t),modn)-h0,modn);
   const g=special?25n:5n;if(diff%g)throw Error("wall");
   let key=diff/g;S.set(key,(S.get(key)||0)+1);N++;
  }
  if(!special && S.size!==m)throw Error([s,k,d,S.size]);
  if(special){
   const Q=new Map();
   for(let t=0;t<m;t++){const a=BigInt(t)*BigInt(t)%BigInt(m);Q.set(a,(Q.get(a)||0)+1);}
   if(JSON.stringify([...S.values()].sort((a,b)=>a-b))!==JSON.stringify([...Q.values()].sort((a,b)=>a-b)))throw Error("squares");
  }
 }
}
return {N,tab};
})();
if(result.N!==15600)throw Error(result.N);
console.log(result.tab); // branch, i, F(0) mod5, D1 mod125, D2 mod125
```

The replay checks all twenty local charts through four normalized digits, including the full critical fiber-size histograms.
