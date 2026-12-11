# The all-odd Rule 30 bank has a sparse joint 2–3–5 atlas

**PROVED for the six internal-mark families.** These families
cover every odd dyadic cylinder, but their stabilized joint
image in Z_2^odd × Z_3 × Z_5 has normalized Haar measure exactly

    3737 / 69120  ≈ 5.40654%.

The joint image is given below by four exponent phases per family.
It includes one 3-adic square fold (spanning two phases) and four
5-adic square folds. This is a statement about independently
specified finite residues, not a density of integer Hamilton
counts or an all-source Collatz law.

Write (N,v) for the actual marked seed and let ε=m mod 4,
with clone width m≥max(B,E,F,1) when working mod (2^B,3^E,5^F).
For B≥6 use the following table, then reduce if a smaller
dyadic precision is wanted. Each bracketed list is in phase
order ε=0,1,2,3. Plain triadic or quintic residues mean full
balls in the indicated modulus. Write □_p for all p-adic
squares, including zero.

| Mark | Dyadic classes and modulus | 3-adic sets | 5-adic sets |
|---|---|---|---|
| (7,3) | [29,17,13,1] mod 32 | [1,0,1,0] mod 3 | [0,3,4,1] mod 5 |
| (8,4) | [63,39,31,7] mod 64 | [1,2,1,2] mod 3 | [0,1,3,2] mod 5 |
| (9,3) | [25,21,9,5] mod 32 | [2,1,2,1] mod 3 | [4,1,2,0] mod 5 |
| (10,4) | [31,11,15,27] mod 32 | [U,2 mod 9,U,2 mod 9] | [C₀+100□₅,0 mod 5,0 mod 5,C₃+50□₅] |
| (10,5) | [3,15,19,31] mod 32 | [1,2,1,2] mod 3 | [D₀+50□₅,0 mod 5,0 mod 5,D₃+25□₅] |
| (11,1) | [31,23,63,55] mod 64 | [14 mod 27,2 mod 9,14 mod 27,2 mod 9] | [3,4,1,0] mod 5 |

Here U=−7−3·109²/464 + 54□₃.
The four capital letters in the last column are the critical
values of the analytic phase functions defined below:

    C₀≡122, C₃≡15, D₀≡66, D₃≡60 (mod 125).

Within one row and phase, the three displayed images are
independent in the CRT sense. Across phases they are not.

## Use the full clone polynomial, then drop nonunits locally

The [internal-mark bank](ramanujan_rule30_all_odd_collatz_cylinders_internal_clone_bank_20261211.md)
uses subset gap counts to prove the exponential polynomial
H(m)=∑_(j≥1) A_j j^m. In table order the full coefficient
vectors (index starts at 1) are

    (-13, 8, 10)
    (-21, 16, 20)
    (-117, -70, 206)
    (-7, -327, 358, 348)
    (-51, -281, 374, 324)
    (-13, -594, 1020, 1920, 240).

Each prime p stabilizes by dropping only the terms with p|j.
The dyadic isometry in the bank proof, restricted from parity
to a full phase modulo four, gains one digit of output
precision. Substituting ε gives the 2-column.

For p=3, the first, second, third and fifth rows reduce to
polynomials in y=2^m with mod-3 unit derivative on the
appropriate unit coset. The powers of 16 give the entire
1+3Z_3 group by the elementary unit lifting
v_3(16^d−1)=1+v_3(d), so fixed ε permits all y≡(−1)^ε.
For the fourth row the polynomial is
348y²−327y−7. When y≡−1 mod 3 its derivative has exact
valuation one and it maps that input ball isometrically after
division by 9. When y≡1, complete the square at 109/232;
the remaining coefficient with y=109/232+3z is 27·116.
The unit 116/2≡1 mod 3 has a square root, producing U exactly.

For the last triadic row use the analytic phase function
below. Its first derivative at zero has valuation 3 in
both even phases and 2 in both odd phases. For even phases
its second and third **Taylor coefficients** have valuation
at least 4 (divide the derivatives by 2! and 3! respectively).
For higher degree k≥4 use v_3(A_j)≥1 on nonconstant unit
bases and v_3(k!)≤(k−1)/2. For odd phases the same bound at
k≥2 gives every nonlinear coefficient valuation ≥3.
Thus in either case the appropriate scaled phase function
has unit linear coefficient and all higher coefficients
divisible by 3, giving the full balls in the table.

## Four exact 5-adic folds

As in [Hardy's newest-vertex atlas](hardy_rule30_ear_joint_235_cylinders_and_5adic_folds_20261211.md),
put x=(m−ε)/4 and interpolate on Z_p by

    G_(p,ε)(x) = ∑_(p∤j) A_j j^ε exp(x log(j^4)).

At 5, v_5(log(j^4))≥1. For regular phases the coefficient
of x has valuation 1, and all higher ones have valuation
at least 2. For the four exceptional 5-adic phases, the
first two derivatives divided by 25 modulo 5 are respectively

| Phase | G'(0)/25 | G''(0)/25 |
|---|---:|---:|
| C₀ | 0 | 3 |
| C₃ | 4 | 4 |
| D₀ | 1 | 4 |
| D₃ | 1 | 2 |

The coefficients follow by expanding log(j^4) through
valuation 2 and plugging in the displayed integer vectors.
Higher terms of G'/25 are divisible by 5. Thus it has a
unique zero x*, using the invertibility of the affine
reduction and digit lifting. In the translated variable
G(x*+z)=G(x*)+25 z² u(z), with u(z) congruent to
4,2,2,1 respectively mod 5. The square root of u(z)/u(0 mod 5)
lies in 1+5Z_5 and gives a bijective isometry after multiplying
by z. This yields the exact scaled square sets, with measure
(1/25)(5/12)=1/60 each. Substitution at the first critical digit
gives the four center residues modulo 125.

## The joint image and its mass

Fix ε. A desired position in each listed local set selects
at least one congruence for x in that prime's power modulus.
At 2 the restricted phase has its own dyadic isometry.
The three choices can therefore be combined by CRT and
advanced to arbitrarily large positive widths. This proves
sufficiency as well as necessity at every finite precision.

In the table all 24 phase rectangles are disjoint except that
(10,4) phase 2 lies wholly inside (10,5) phase 1. The only
other dyadic overlaps are 31 or 63 mod 64, where either the
3-digit or the 5-digit separates the rows. Relative to the
odd 2-adic units, mod-32 and mod-64 balls have masses 1/16
and 1/32. A 3-adic square set has measure 3/8, so U has mass
1/72. Summing the disjoint products gives 3737/69120.
In particular the order-11 mark that completes the dyadic
atlas at 23 mod 32 supplies only 2 mod 9 in the triadic read,
and separate 5-adic classes at 23 and 55 mod 64.

[S73](../../00-navigation/S73.md) distinguishes exact clock
phase from a repeated scalar, as needed when CRT is applied
only after fixing ε. The classical [Mahler interpolation
paper](https://content.ems.press/assets/public/full-texts/books/252/chapters/online-pdf/252-chapter-4989.pdf#page=1)
recovers continuous p-adic functions from finite differences
on the dense ordinary integers; here the unit exponential
phase admits the stronger analytic derivative test. Neither
Mahler interpolation nor the fold calculation implies an
integer stopping-time statement. Next test: optimize the
bank under a joint 3-adic or 5-adic target rather than under
dyadic coverage alone.

Replay: 127,488 raw phase values over the two odd primes,
including independently solved 5-adic critical centers.

```js
const H=[[7,3,[-13,8,10]],[8,4,[-21,16,20]],[9,3,[-117,-70,206]],[10,4,[-7,-327,358,348]],[10,5,[-51,-281,374,324]],[11,1,[-13,-594,1020,1920,240]]];
const mod=(a,m)=>(a%m+m)%m;
const vp=(a,p)=>{if(!a)return 99;let s=0;while(a%p===0n)a/=p,s++;return s;};
function pw(a,k,m){let r=1n;for(;k;k>>=1n,a=a*a%m)if(k&1n)r=r*a%m;return r;}
function logp(q,p,K){
 const X=p**BigInt(K),t=q-1n;
 let v=0n;
 for(let i=1;i<3*K;i++){
  const k=vp(BigInt(i),p),r=p**BigInt(k);
  const u=pw(t,BigInt(i),X*r)/r;
  const I=pw(BigInt(i)/r,(X-X/p)-1n,X);
  v=mod(v+(i%2?1n:-1n)*u*I,X);
 }
 return v;
}
function profile(H,p,r,K){
 const X=p**BigInt(K),a=H.map((c,i)=>({i:i+1,c:BigInt(c)})).filter(z=>BigInt(z.i)%p);
 const der=[], val=a.reduce((s,z)=>s+z.c*BigInt(z.i)**BigInt(r),0n);
 for(let k=1;k<=6;k++)der.push(mod(a.reduce((s,z)=>s+z.c*BigInt(z.i)**BigInt(r)*pw(logp(BigInt(z.i)**4n,p,K),BigInt(k),X),0n),X));
 return {val:String(val),ders:der.map(z=>[vp(z,p),String(z/(p**BigInt(Math.min(K,vp(z,p))))%p)])};
}

const table=[
 [[29,5,1,1,0],[17,5,0,1,3],[13,5,1,1,4],[1,5,0,1,1]],
 [[63,6,1,1,0],[39,6,2,1,1],[31,6,1,1,3],[7,6,2,1,2]],
 [[25,5,2,1,4],[21,5,1,1,1],[9,5,2,1,2],[5,5,1,1,0]],
 [[31,5,14,3,122,4],[11,5,2,2,0],[15,5,14,3,0],[27,5,2,2,15,2]],
 [[3,5,1,1,66,2],[15,5,2,1,0],[19,5,1,1,0],[31,5,2,1,60,1]],
 [[31,6,14,3,3],[23,6,2,2,4],[63,6,14,3,1],[55,6,2,2,0]]
];
function values(A,p,r,K){
 const M=p**BigInt(K),v=[],q=[];
 for(let i=1;i<=A.length;i++)if(BigInt(i)%p){
  v.push(mod(BigInt(A[i-1])*pw(BigInt(i),BigInt(r),M),M));q.push(BigInt(i)**4n%M);
 }const seen=new Set();
 for(let n=0;n<Number(M/p);n++){
  seen.add(Number(mod(v.reduce((a,b)=>a+b,0n),M)));
  for(let j=0;j<v.length;j++)v[j]=v[j]*q[j]%M;
 }return seen;
}
function foldCenter(A,r,K){
 const p=5n,M=p**BigInt(K+3),ell=[],a=[],q=[];
 for(let i=1;i<=A.length;i++)if(i%5){
  q.push(BigInt(i));ell.push(logp(BigInt(i)**4n,p,K+3));
  a.push(BigInt(A[i-1])*BigInt(i)**BigInt(r));
 }
 let x=0n;
 const d=x=>mod(q.reduce((s,j,i)=>s+a[i]*ell[i]*pw(j,4n*x,M),0n),M)/25n;
 for(let h=1n;h<5n**BigInt(K);h*=5n){
  const R=[0n,1n,2n,3n,4n].map(j=>x+j*h).filter(y=>d(y)%(5n*h)===0n);
  if(R.length!==1)throw Error("Hensel");x=R[0];
 }
 return mod(q.reduce((s,j,i)=>s+a[i]*pw(j,4n*x,M),0n),M);
}
let count=0;
for(let i=0;i<H.length;i++)for(let r=0;r<4;r++)for(const p of [3n,5n]){
 const A=H[i][2],B=table[i][r],K=p===3n?8:6,M=p**BigInt(K);
 let out=new Set(),s=center(i,r,p,K);
 function center(i,r,p,K){
  if(p===3n&&i===3&&r%2===0)
   return mod(-7n-3n*109n**2n*pw(464n,M-M/3n-1n,M),M);
  if(p===5n&&B.length===6)return foldCenter(A,r,K);
  return null;
 }
 if(s!==null){
  if(p===5n&&Number(s%125n)!==B[4])throw Error("center");
  const b=p===5n?25n*BigInt(B[5]):54n;
  for(let x=0n;x<M;x++)out.add(Number(mod(s+b*x*x,M)));
 }else{
  const q=p===3n?p**BigInt(B[3]):5n,a=p===3n?B[2]:B[4];
  for(let x=BigInt(a);x<M;x+=q)out.add(Number(x));
 }
 let obs=values(A,p,r,K);
 if(obs.size!==out.size||[...obs].some(x=>!out.has(x)))throw Error([i,r,String(p),obs.size,out.size]);
 count+=Number(M/p);
}
console.log({count});
```
