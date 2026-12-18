# One antipodal Krawtchouk certificate for a whole distance window

[Euler's five-through-eight-lie table](https://github.com/eliottcassidy2000/math/blob/91e0ea2df074b30f6e6a9a36f7dbae3db1136601/research/rule30-antipodal-five-through-eight-lie-lower-bounds.md) includes two instances of a single polynomial template. Keeping the template instead of solving linear programs at each length gives fixed-read lower bounds through thirteen lies, with exact short replay. The original pivot code has 131072 phases and is antipodal because the tape flips at the half-period.

For r≥0 put n=46+4r, d=15+2r, and write K_j for the binary length-n Krawtchouk polynomials. Let
```
P = (3319+1137r+90r²) K_2 + (546+90r) K_4 + 45 K_6
    + 75 K_(n−4) + (830+150r) K_(n−2) + (7425+1735r+150r²) K_n
D = 8820 + 8456r + 2724 binom(r,2) + 360 binom(r,3).
```
The coefficients are positive. For i=d,d+1,…,n/2 the nine exact values of P(i)+D, **independent of r**, are
```
0, 0, −71680, −36864, 0, 0, 0, 0, −16384.
```
By symmetry, the same certificate covers the other half of the middle width-16 window. From [the squared character moment identity](rule30-antipodal-delsarte-three-and-four-lie-bounds.md) any antipodal code of this minimum distance satisfies |C| ≤ floor(2+2P(0)/D).

For r=0,…,6 the resulting upper bounds are respectively 119536,102526,100204,103654,110345,119310,130117. All are strictly below 131072. Thus for 7,8,9,10,11,12,13 lies the fixed-read lower bounds are **47,51,55,59,63,67,71**. The last rules out length 70 by 955 codewords. Two of these were already in Euler's discrete table; the parametrization and the last five are the new claims. The result also applies to error/erasure combinations requiring those distances. These are bounds, not matching constructions.

## Why four exact checks prove the whole template

Write x=n−2i=16−2j at i=d+j. This is fixed for each j=0,…,8 while varying r. From
```
∑ K_m(i) t^m = (1−t²)^((n−x)/2) (1+t)^x
```
K_m(i) for fixed m≤6 is a polynomial in r of degree at most ⌊m/2⌋. Also K_(n−m)(i)=(−1)^i K_m(i) by reversing the generating polynomial. At each j, (−1)^(d+j) is fixed as r varies. Hence P(i)+D is a polynomial of degree at most three in r. Four exact binomial evaluations certify its constant value. This proof gives a reusable comparison template rather than an extrapolation from a few lengths.

~~~js
function C(n,k){if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;}
function K(n,k,i){let r=0n;for(let h=0;h<=k;h++)r+=(h&1?-1n:1n)*C(i,h)*C(n-i,k-h);return r;}
function f(r){
 const n=46+4*r,d=15+2*r;
 const W=[[2,3319+1137*r+90*r*r],[4,546+90*r],[6,45],[n-4,75],[n-2,830+150*r],[n,7425+1735*r+150*r*r]];
 const P=i=>W.reduce((q,[k,w])=>q+BigInt(w)*K(n,k,i),0n);
 const D=8820n+8456n*BigInt(r)+2724n*C(r,2)+360n*C(r,3);
 return {d,D,P};
}
const expected=[0,0,-71680,-36864,0,0,0,0,-16384].map(BigInt);
for(let r=0;r<4;r++){const {d,D,P}=f(r);expected.forEach((v,j)=>{if(P(d+j)+D!==v)throw Error("identity");});}
const limits=[119536,102526,100204,103654,110345,119310,130117].map(BigInt);
limits.forEach((v,r)=>{const {D,P}=f(r);if(2n+2n*P(0)/D!==v||v>=131072n)throw Error("bound");});
~~~

The still-open 52-read two-lie construction is a different distance-five problem; these certificates do not settle it.
