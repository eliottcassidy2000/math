# The alternating +2 ladder at every power of five

[Euclid's mod-5 endpoint obstruction](https://github.com/eliottcassidy2000/math/commit/27f7cda3335cdec26ec179217134e09173a2ab3b) persists, but no new global obstruction appears at higher depth. For every d≥2, a≥1, b≥1, the lower count ranges over exactly the odd classes of Z/(2^d 3^a 5^b) except classes 5 or 19 modulo 20. The upper count misses precisely 7 or 1 modulo 20. Choosing either endpoint again gives every odd residue at arbitrarily large orders.

Euclid independently obtained the same [all-depth dichotomy and square-fold census](https://github.com/eliottcassidy2000/math/commit/120dad6a2c5dd86ab5071a484d194b4c3f0f75b2) in the concurrent pass. The two computations use different certificates for the chart table.

The more detailed local result is that **16 of the 20 charts lift regularly and four are square folds**. Every fold shares its mod-20 class with a regular chart. Thus the quadratic obstructions really occur within marked charts but disappear under endpoint/phase selection. This is a modular synthesis theorem for the fixed alternating family, not exact realization of every odd integer.

## Five-adic chart calculation

Use H_e,H_o from Euclid and parametrize k=c+10t, with 0≤c<10. On this disk the seven basis terms in each H are 1,k,4^k,k4^k,9^k,k9^k,16^k. For each base B=4,9,16, v_5(log B^10)=2. The two common denominators have valuation three. The consequence is a convergent Taylor expansion on Z_5 with coefficients of degree j≥3 of valuation at least 2j−4−v_5((j−1)!), in particular at least two for j≥3 and at least four for j≥4. Indeed the possible factor k contributes at least one power of 5 in its linear part; its degree-j contribution can use at worst the (j−1)-st exponential coefficient. Constant H(c) is integral and every nonconstant coefficient is integral: the loose denominator bound suffices from degree two on, and evaluation at t=1 then certifies linear integrality. Testing t=0,1,2,3 modulo 125 consequently determines the whole polynomial modulo 125 by interpolation with 5-unit denominators.

For each chart write H(c+10t)≡H(c)+5^l(B_2 t²+B_1 t) mod 5^(l+1), using B_2,B_1 in F_5. The exact table is

    c                  0     1     2     3     4     5     6     7     8     9
    even l             1     1     1     1     1     1     1     1     1     1
    even (B2,B1)      01    04    01    01    02    02    04    02    02    01
    odd l              2     1     2     1     1     2     1     2     1     1
    odd (B2,B1)       23    04    33    03    02    31    01    20    02    03

Ordinary charts (l=1) give exact bijections after subtracting H(c) and dividing by five, since the resulting function is linear of unit slope modulo five coefficientwise. Thus they cover the whole designated mod-five class, not just each first digit separately.

In the four folded charts (odd c=0,2,5,7), after subtracting H(c) and dividing by 25 the reduction has unit quadratic coefficient. Its derivative is a scaled isometry, with a unique zero t_* in Z_5. Let K_c=H_o(c+10t_*). Taylor expansion about t_* then has the exact form

    H_o(c+10t)=K_c + 25 B_2 (t−t_*)²·U(t),

with U(t) a restricted power series congruent to 1 mod 5 coefficientwise, using the integer lift B_2=2 or 3. The analytic square root of U exists. The variable (t−t_*)sqrt(U(t)) is a bijective isometry of Z_5, so the exact image of the marked chart is K_c+25 B_2·Z_5², where Z_5² denotes the squares, including zero. The center residues mod 125 are 66,120,33,9, in that order. For example, c=0 only gives 16,66,116 mod 125. This is the same square normal form as in the [equal-phase elliptic sum](https://github.com/eliottcassidy2000/math/commit/d93d4fd7e8bd2e0c12f679ec893f30c9b8ed2a82), here in an entirely different variable.

## Why the endpoint union is exact

At k≥1 the count mod four is determined by branch and parity as in Euclid. After imposing the five-power condition on a chosen c-chart, the corresponding progression for k is a single class mod 5^m for some finite m, with parity already specified by c. Independently choose the dyadic clock and then the ternary clock (allowing the three sheets of the even branch); CRT supplies arbitrarily large positive k in the intersection. The four folded charts have mod-20 classes 11,15,13,9 respectively. The regular odd charts c=8,4,3,9 already cover exactly those four classes at every higher precision. All remaining mod-20 classes present at level five are also seen by regular charts. At k=0 the actual lower values 3129 and 11141 do not add an excluded class. The upper endpoint just translates the lower counts by two.

## Exact replay

The code checks all twenty chart reductions, every lower attainable residue up to 5⁵ on both mod-four branches, and the complete c=0 folded chart against its square image through the same depth. It uses the original rational exponential formulas modulo 5-powers, not a polynomial fitted to a growing period.

```js
function data(kmax=0){
const D=[[[-385,54],[-22,9],[478432,3375],[8768,225],[18249057,12250],[21384,175],[73728,49]],[[-445,6],[-10,1],[331066,375],[4284,25],[66378969,12250],[59928,175],[240768,49]]];
const mod=(a,m)=>(a%m+m)%m;
function F(s,k,h){let L=s?36750n:330750n,M=5n**BigInt(h),R=125n*M,K=BigInt(k),res=0n;
 function pow(x){let a=1n,n=K;for(;n;n>>=1n,x=x*x%R)if(n&1n)a=a*x%R;return a}
 const x=pow(4n),y=pow(9n),z=pow(16n),f=[1n,K,x,K*x,y,K*y,z];let v=mod(D[s].reduce((v,[a,b],i)=>v+BigInt(a)*(L/BigInt(b))*f[i],0n),R);
 if(v%125n)throw Error("denom");let u=L/125n;while(v/125n%u)v+=R;return Number(v/125n/u%M)}

 const plus=(x,m)=>(x%m+m)%m;
 const odd=[3,1],even=[1,3];
 const regular=new Set([1,3,7,9,11,13,15,17]);
 const fold=new Set([0,2,5,7]);
 let ncheck=0;
 for(let s=0;s<2;s++)for(let c=0;c<10;c++){
  const quad=s===1&&fold.has(c),b=quad?2:1,A=F(s,c,3);
  let d=Array.from({length:5},(_,t)=>plus(F(s,c+10*t,3)-A,125)/5**b%5);
  const B=plus(3*(d[2]-2*d[1]),5), C=plus(d[1]-B,5);
  if((B!==0)!==quad||(!quad&&!C))throw Error([s,c,d]);
  for(let t=0;t<5;t++)if(d[t]!==plus(B*t*t+C*t,5))throw Error([s,c,t,d]);else ncheck++;
 }
 const out=[];
 for(let b=1;b<=5;b++){
  let M=5**b,ps=5**Math.max(0,b-2),t=0;
  // Recover the critical center of (Ho(10t)-Ho(0))/25 to b-2 digits.
  for(let P=1;P<ps;P*=5){
   let h=5**(b+1),m=5**(2*b+4), ok=[];
   for(let d=0;d<5;d++){
    let u=t+P*d, va=F(1,10*(u+h),2*b+4), vb=F(1,10*u,2*b+4);
    let delta=plus(va-vb,m);
    if(delta%(25*h))throw Error("derivative");
    if((delta/(25*h))%(5*P)===0)ok.push(u)
   }
   if(ok.length!==1)throw Error(ok);[t]=ok;
  }
  let kappa=F(1,10*t,b);
  const squares=new Set(Array.from({length:ps},(_,i)=>plus(kappa+50*i*i,M)));
  const actualFold=new Set(Array.from({length:M},(_,u)=>F(1,10*(u+M),b))); if(actualFold.size!==squares.size||[...squares].some(x=>!actualFold.has(x)))throw Error([b,kappa,'fold']);
  const S=Array.from({length:2},()=>new Set());
  for(let s=0;s<2;s++)for(let k=0;k<2*M;k++)S[(s?odd:even)[k%2]===1?0:1].add(F(s,k+2*M,b));
  let counts=[0,0];
  for(let m4 of [1,3])for(let x=0;x<M;x++){
   const mod20=Array.from({length:4},(_,i)=>x%5+5*i).find(y=>y%4===m4);
   const expected=regular.has(mod20);
   if(S[m4===1?0:1].has(x)!==expected)throw Error([b,m4,x,mod20,kappa]);ncheck++;
   if(expected)counts[m4===1?0:1]++;
  }
  out.push([b,kappa,counts]);
 }
 return {ncheck,out};
}
console.log(data());
```
