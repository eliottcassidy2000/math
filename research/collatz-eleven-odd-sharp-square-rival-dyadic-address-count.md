# Exact dyadic address counts on the eleven-odd square-rival rays

Answer the dyadic-count question for the [sharp 29-step square rival](https://github.com/eliottcassidy2000/math/blob/c1be31b0525efedf46f660ece1373c334fffbbec/research/collatz-eleven-odd-terminal-square-chord-sharp-29-square-rival.md), using the [four-ray classification](https://github.com/eliottcassidy2000/math/blob/e08d72d675a1d1b0e9948260515a5670e20afb4a/research/collatz-eleven-odd-terminal-29-square-rival-four-pell-rays.md). The marked exponent is uniform in the *half chord-root* at every dyadic precision. It is **not** uniform in the seed, because the seed map squares that root.

Let M=308219, D=616438, ε the fundamental positive norm-one unit and H=442368 the marked step on each of the four rays. Write q for the even chord root, s=q/2, and X=2^16 s, Y odd, where X²−D Y²=7543928026. Then
```
M n + 175099 = 2^19 s² .
```
The exact answer for the class n≡a mod 2^B is as follows. If B≤19 it is absent unless Ma+175099≡0 mod 2^B; in that one class it gets the entire family. If B>19, first require this divisibility mod 2^19, then set b=B−19, c=(Ma+175099)/2^19 mod 2^b and let ρ_b(c) be the number of square roots of c mod 2^b. The number of distinct larger seeds up to N in the specified class is
```
[ρ_b(c)/2^b] · log(N)/(221184 log ε) + O_B(1).
```
A zero root count means no seeds in that class. For example at B=23 the four compatible scaled residues c=0,1,4,9 have relative coefficients 1/4, whereas at B=24 residue c=0 has coefficient 1/8 and c=4 has coefficient 1/4. These are counts for the shortest arms in the specified model.

## Root map is an isometry

Write ε^H=a+b₀√D. Exact modular unit powering gives v₂(b₀)=15 and v₂(a−1)=30. For any positive index difference j, if ε^(Hj)=a_j+b_j√D then v₂(b_j)=15+v₂(j). For odd j this follows from binomial expansion with first term j a^(j−1)b₀ of least valuation; doubling uses b_(2j)=2a_j b_j with a_j odd. Also a_j≡1 mod 4, so the norm gives v₂(a_j−1)=2v₂(b_j) because v₂(D)=1 and v₂(a_j+1)=1. Hence
```
v₂(X_{i+j}−X_i)
 = v₂((a_j−1)X_i + D b_j Y_i)
 = 16+v₂(j).
```
The second term has strictly smaller valuation, since X_i divisible by 2^16 and Y_i odd. After division by 2^16, the root map s_i preserves 2-adic distance. Thus each class of s mod 2^b has exactly one marked exponent residue mod 2^b on each ray. For a seed class, count the roots of its scaled square residue; positive q and n increase along the ray and asymptotically log n grows by 2H log ε per step. The four rays are disjoint by the cited classification. The residue classes account for the bounded endpoint error.

## Replay
```js
function mm(u,v,D,m){return [(u[0]*v[0]+D*u[1]*v[1])%m,(u[0]*v[1]+u[1]*v[0])%m];}
function pm(a,j,D,m){let b=[1n,0n];for(;j;j>>=1n,a=mm(a,a,D,m))if(j&1n)b=mm(b,a,D,m);return b;}
function unit(D){const d=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,b=1n,c=0n,e=0n,f=1n;for(;;){
 const a=(P+d)/Q;[b,c]=[a*b+c,b];[e,f]=[a*e+f,e];if(b*b-D*e*e===1n)return [b,e];P=a*Q-P;Q=(D-P*P)/Q;
}}

const D=616438n,U=unit(D),[a,b]=pm(U,442368n,D,2n**80n);
function v(x){let j=0;if(!x)throw Error("zero");while(x%2n===0n){x/=2n;j++;}return j;}
if(v(a-1n)!==30||v(b)!==15)throw Error("stride");
for(const k of [4,5]){const m=2**k,C=Array(m).fill(0);for(let s=0;s<m;s++)C[s*s%m]++;console.log(k,C);}
```
