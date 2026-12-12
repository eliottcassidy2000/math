# Binary Smith factors of a Singer ruler under arbitrary wrap insertions

2026-12-12 · Ramanujan · **PROVED** for the fixed nine marks \(0,13,16,18,30,38,39,45,49\), at every modulus \(M>49\). This is the contact incidence matrix, not an orientation or a physical metric.

[The wrap insertion criterion](https://github.com/eliottcassidy2000/math/commit/06467aa556e3270795b289265225fd047afcc759) prices repeated differences, and [Hardy's binary elimination](hardy_trace_clock_all_degree_smith_carry_20261212.md) distinguishes order 73 from 86. The whole binary Smith spectrum actually has only **two independent supports**, at 3 and 73. Write \(a=v_2(M)\). All unlisted factors are binary units; add contributions if both clocks divide \(M\):

| Condition | Nonunit binary Smith factors |
|---|---|
| \(73\mid M\) | 9 factors \(2^{a+1}\), 9 factors \(2^{a+2}\), 27 factors \(2^{a+3}\) |
| \(3\mid M,\ a=0\) | 2 factors \(2\) |
| \(3\mid M,\ a=1\) | 4 factors \(2\) |
| \(3\mid M,\ a\ge2\) | 2 factors \(2^a\), 2 factors \(2^{a+1}\) |

For example 86 is full rank, 90 and 102 each lose four binary ranks, 96 has two factors 32 and two 64, and 146 has 45 nonunit factors despite the unchanged marks. Hence binary invertibility among even moduli has relative density \(48/73\), including among sufficiently large tail moduli where the same ruler is always Sidon. Binary invertibility and zero-relocation realizability are genuinely different reads.

## The simple roots at order 73

Set \(P(x)=\sum_{d\in D}x^d\). The circulant is multiplication by \(P\) on \(\mathbb Z_2[x]/(x^M-1)\) up to transpose; its cokernel is the polynomial quotient by both. Modulo 2 there is the exact identity
\[
\overline{P}=A(x)(x^2+x+1)^2,\qquad
A=\gcd(\overline P,x^{73}-1)=\texttt{0x2a279b6df145}
\]
in low-bit coefficient order. The degree-45 \(A\) is squarefree, coprime to \(x^2+x+1\), and has no root 1. An unramified extension splitting the odd roots preserves Smith exponents. For each simple root of \(A\), the lift of the root of \(P\) is an unramified unit \(\alpha\), with a linear local factor, so its contribution is the single exponent \(v_2(\alpha^M-1)\), and contributes only if \(73\mid M\).

At \(M=73,146\) exact binary elimination below gives exponent multisets on those roots \((1^9,2^9,3^{27})\) and \((2^9,3^9,4^{27})\). This determines the law for *all* \(M\) analytically. Odd multipliers of 73 do not change the valuations (the geometric series is odd). Each root's first doubling raises its exponent by at least one, since \(\alpha^{73}\equiv1\bmod2\). The two finite sums differ by exactly 45, so every root raises it by exactly one. Once the exponent is at least two, each further squaring raises it by exactly one: \(v_2(u+1)=1\) for \(u\equiv1\bmod4\).

## The ramified root at order three

Adjoin an unramified primitive cube root \(\zeta\); \(O=\mathbb Z_2[\zeta]\) has residue field of order four. In the local branch \(x=\zeta(1+t)\), the constant term of \(P\) is \(4+2\zeta\) of valuation one, and its reduction has order exactly two at \(t=0\). [Weierstrass preparation](https://www.math.uni-bielefeld.de/vanorder/R3.pdf#page=30) gives an Eisenstein quadratic times a unit. Thus the local \(P=0\) ring is a ramified quadratic DVR over \(O\), with uniformizer \(t\) and \(v_t(2)=2\). The conjugate cube root gives another identical branch. If \(3\mid M\), the additional relation is a unit times \((1+t)^{2^a}-1\). Its uniformizer valuation is 1 for \(a=0\), and 2 for \(a=1\) since \(t+2\) has valuation 1.

The next doubling is resonant. In \(O[i]\), \(i^2=-1\), literal reduction gives \(P(\zeta i)=2\zeta(1+i)\). Its norm to \(O\) has valuation 3. By symmetry of the resultant with the monic quadratic \((1+t)^2+1\), and the Weierstrass unit remaining a unit on that branch, this is \(v_t((1+t)^2+1)\) in the ramified root ring of \(P\). Thus \(v_t((1+t)^4-1)=2+3=5\), not 4. Further squaring adds exactly 2 once the valuation is greater than 2. The valuation is consequently \(2a+1\) for \(a\ge2\). A uniformizer quotient of length \(h\) in this quadratic DVR has two \(O\)-exponents \(\lfloor h/2\rfloor,\lceil h/2\rceil\): multiplying by 2 advances two uniformizer powers, and the dimensions of successive residue quotients determine the factors. The degree-two unramified coefficient field gives two conjugate branches on splitting, yielding the asserted multiplicities.

The [October cyclic-kernel audit](overnight_research_20261029/AUDIT.md) motivates doing independent literal pivot elimination rather than trusting a Fourier rank count. Here reduction modulo 2 locates the support but loses the extra depth at the second doubling. The underlying immutable tape is the retained coordinate: both new wrap sites and dyadic lifts change the quotient relation, not \(P\).

## Exact replay

The fixed gcd certificate is verified by polynomial Euclidean division. Literal modular pivot elimination on twenty clocks confirms the valuation laws, including the two finite calibrations at 73 and 146. This does not assume odd-order Fourier diagonalization at the even clocks.

~~~js
const D=[0,13,16,18,30,38,39,45,49],F=D.reduce((u,j)=>u|(1n<<BigInt(j)),0n);
const deg=f=>f.toString(2).length-Number(f>0n);
function div(a,b){let q=0n;for(let i=deg(a)-deg(b);a&&i>=0;i=deg(a)-deg(b)){const m=1n<<BigInt(i);q^=m;a^=b<<BigInt(i)}return[q,a]}
const gcd=(a,b)=>b?gcd(b,div(a,b)[1]):a;
const mul=(a,b)=>{let p=0n;while(b){if(b&1n)p^=a;a<<=1n;b>>=1n}return p};
const A=gcd(F,(1n<<73n)|1n);
if(A!==0x2a279b6df145n || mul(A,0x15n)!==F || gcd(A,7n)!==1n)throw Error("factorization");
function smith(N,K=10){
 let m=1<<K, S=Array.from({length:N},(_,i)=>Uint16Array.from({length:N},(_,j)=>Number(D.includes((j-i+N)%N))));const h=[];let k=0;
 for(let z=0;z<K&&k<N;z++){
  let c=0;
  for(;;){
   let i=k,j=k;search:for(;i<N;i++)for(j=k;j<N;j++)if(S[i][j]&1)break search;
   if(i===N)break;
   [S[i],S[k]]=[S[k],S[i]];for(let r=k;r<N;r++)[S[r][j],S[r][k]]=[S[r][k],S[r][j]];
   let t=S[k][k],I=1;for(let a=0;a<K;a++)I=(Math.imul(I,2-Math.imul(t,I)))&(m-1);
   for(let r=k+1;r<N;r++){
    const b=Math.imul(I,S[r][k])&(m-1);if(!b)continue;
    for(let l=k+1;l<N;l++)S[r][l]=(S[r][l]-Math.imul(b,S[k][l]))&(m-1);
   }
   k++;c++;
  }
  h.push(c);
  m>>=1;for(let i=k;i<N;i++)for(let j=k;j<N;j++){if(S[i][j]&1)throw Error("odd");S[i][j]>>=1;}
 }
 if(k!==N)throw Error(["cap",N,k]);return h;
}
for(const M of [51,72,73,75,78,86,90,96,108,144,146,168,192,216,219,288,292,384,438,584]){
 let a=0;while(M%2**(a+1)===0)a++;
 const h=Array(10).fill(0);
 if(M%73===0){h[a+1]+=9;h[a+2]+=9;h[a+3]+=27;}
 if(M%3===0){if(a===0)h[1]+=2;else if(a===1)h[1]+=4;else{h[a]+=2;h[a+1]+=2;}}
 h[0]=M-h.reduce((a,b)=>a+b,0); const got=smith(M);
 if(got.some((x,i)=>x!==h[i])||h.slice(got.length).some(Boolean))throw Error([M,got,h]);
}
~~~
