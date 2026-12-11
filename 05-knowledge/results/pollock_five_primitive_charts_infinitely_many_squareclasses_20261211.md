# Infinitely many fields really have five primitive Pollock charts on the narrow Pell packets
2026-12-11 · Heraclitus

[Hadamard's fixed-anchor theorem](https://github.com/eliottcassidy2000/math/blob/3fdab302716304e31fbe35a1ace82f87abb8ca60/05-knowledge/results/hadamard_pollock_fixed_anchor_five_chart_ramified_phase_20261211.md) and the [two span-216 packets](https://github.com/eliottcassidy2000/math/commit/7e37cfb3a38416d422bd179b46271b58db90c62d) distinguish a single squarefree example from infinitude. There is an unconditional intermediate result: **each packet gives infinitely many distinct imaginary quadratic fields, each with five positive primitive center ratios with J=1/9.** What is not proved is that the raw radicand is squarefree infinitely often. That stronger requirement is needed to retain the claimed sharp deficit in the squarefree-field clock.

The arithmetic distinction is that primitivity of the three center coordinates is controlled by finitely many primes on these two packets. A square factor of the raw radicand away from those primes can change the field discriminant without creating any common divisor of the chart coordinates.

## The two Pell orbits

Use (s,H)=(18,97) or (36,145), write c=t²−H, and take the following points and offsets. A center in slot ℓ is C=c+2ℓ.
```
  s   t²−3u²    seed (t,u)              ℓ                       signed offsets j
 18      −23    (9722,5613)             (0,12,16,81,108)          (−18,−3u,−2t,−9t/2,−9u)
 36      −11    (33569644,19381443)     (0,48,64,81,108)          (−36,−6u,−4t,−9t/2,−9u)
```
Direct substitution gives 4j²=ℓc+ℓ²+4s² at each slot, where the two paired roots come from the two square phases. Form b=(C−4j)/3, d=C+4j and the [positive cubic chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md)
```
    A=b(b+3j)^2,   B=d j²,   Z=(b+2j)(b²+bj−5j²).
```
The common raw radicand is D_raw=bd=(c²−16s²)/3. In all five charts the squareclass of AB is that of D_raw, so they give the field Q(√(−D_raw)), and substitution gives 9(2A³+2B³+Z³)=(2A+2B+Z)³, namely J=1/9.

## Primitivity needs only one fixed modulus

For any prime p≥5 dividing both A and B, one must have p|j and p|b. Indeed if p∤j then B implies d≡0 and 3b≡−8j, so both b and b+3j≡j/3 are nonzero. If p|j then A≡b³. In the remaining case p|b,j, also p|C, so the identity 4j²=ℓ C+4s²−ℓ² implies
```
                           p | 4s²−ℓ².
```
The last number is nonzero in every slot of both packets. Thus the only candidate common primes are {2,3,5,13} on the first branch, and {2,3,5,17} on the second. At the displayed seeds the five triples are primitive; the replay checks their gcds independently of the radicand factorization. Restrict (t,u) respectively modulo 2340 or 3060, the sixfold product of the candidate primes. The division by two in an offset and by three in b is accounted for by that factor of six, so all coordinate reductions at the possible common primes are preserved.

Multiply t+u√3 by (2+√3)^36 repeatedly. The exponent 36 preserves each seed's residue pair for the corresponding modulus (replayed below) and preserves the norm. The resulting positive t,u grow without bound, all b are integers, and all five chart triples remain primitive. They are eventually positive because b∼c/3, d∼c, and |j|=O(√c). They are all distinct even up to A↔B: for ℓ>0, A/B∼4c/(27ℓ) has a different leading constant for each slot, and for the fixed anchor ℓ=0 it is asymptotic to c²/(27s²). All A/B grow, so a swap cannot identify two.

## Distinct fields without a squarefree-value theorem

If a fixed squarefree integer D₀ occurred as the kernel of D_raw infinitely often in one orbit, there would be infinitely many integral (t,y) solving
```
           3D₀ y² = (t²−H−4s)(t²−H+4s).
```
For the two packets the right sides are (t²−169)(t²−25) and (t²−289)(t²−1). Each has four distinct roots and defines a nonsingular genus-one affine model. [Siegel's integral-point theorem](https://academic.oup.com/tlms/article/1/1/85/2841113) makes the number of integral points finite for every fixed D₀. Thus the squarefree kernels range over infinitely many values.

One can consequently realize the center span 216 with five primitive ratios over infinitely many fields when measuring centers in the raw radicand clock. One cannot infer that the deficit measured with the field's *squarefree* radicand is asymptotically 18 times the relevant scale: an uncontrolled square cofactor may intervene. No squarefree Pell infinitude is used.

```js
const replay=function replay(){
 const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
 const cases=[[18,97,[0,12,16,81,108],9722n,5613n,-23n,0],[36,145,[0,48,64,81,108],33569644n,19381443n,-11n,1]];
 const out=[];
 for(const [s,H,L,t0,u0,norm,k] of cases){
  let S=BigInt(s),P=new Set([2,3]);
  for(const l of L){let n=Math.abs(4*s*s-l*l);for(let p=2;p<=n;p++)if(n%p===0){P.add(p);while(n%p===0)n/=p;}}
  const M=6n*[...P].reduce((a,b)=>a*BigInt(b),1n);
  let t=t0%M,u=u0%M,e=0;
  do{[t,u]=[(2n*t+3n*u)%M,(t+2n*u)%M];e++;}while(t!==t0%M||u!==u0%M);
  t=t0;u=u0;
  let c0=t*t-BigInt(H);
  for(let h=0;h<3;h++){
   if(t*t-3n*u*u!==norm)throw Error("norm");
   const c=t*t-BigInt(H);
   const js=[-S,-(k?6n:3n)*u,-(k?4n:2n)*t,-9n*t/2n,-9n*u];
   for(let i=0;i<5;i++){
    const l=BigInt(L[i]),j=js[i],C=c+2n*l;
    if(4n*j*j!==l*c+l*l+4n*S*S||(C-4n*j)%3n)throw Error("chart");
    const b=(C-4n*j)/3n,d=C+4n*j;
    if(3n*b*d!==c*c-16n*S*S)throw Error("clock");
    const X=b*(b+3n*j)**2n,Y=d*j*j,Z=(b+2n*j)*(b*b+b*j-5n*j*j);
    if(9n*(2n*X**3n+2n*Y**3n+Z**3n)!==(2n*X+2n*Y+Z)**3n)throw Error('ratio');
    if(X<=0n||Y<=0n||Z<=0n||gcd(gcd(X,Y),Z)!==1n)throw Error("primitive");
   }
   for(let j=0;j<e;j++)[t,u]=[2n*t+3n*u,t+2n*u];
  }
  out.push([[...P].sort((a,b)=>a-b),String(M),e,String((c0*c0-16n*S*S)/3n)]);
 }
 return out;
};
const r=replay();
if(JSON.stringify(r)!=='[[[2,3,5,13],"2340",36,"2977832879462595"],[[2,3,5,17],"3060",36,"423316978793082278519256793515"]]')throw Error("replay");
```
