# Prime Riesel coefficients that are also obstinate, and the mark on the 24-clock

There are infinitely many primes in **34,063,633 mod 346,729,110**, and every prime in this progression is both a Riesel coefficient and obstinate (not a sum of a prime and a positive power of two). In fact every positive integer in this progression has both properties apart from possibly being prime itself; the first displayed representative, 34,063,633, is prime. This is an explicit progression, not a lower bound for the least Riesel coefficient.

## Reflect the exponent and keep the proper-divisor check

The [archived 509203 wheel](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) uses primes (3,5,7,13,17,241) of respective orders (2,4,3,12,8,24). On k=509203 their minus-sign phases are (0,1,2,7,7,3), which cover all 24 slots. Write (M=2prod p=11{,}184{,}810). For any positive (xequiv509203mod M), every (x2^n-1) has a proper divisor from the wheel for (n\ge1). Reflecting (nmapsto-n) in the residue clock shows every positive (x-2^n) also has a wheel divisor. This is exactly the same congruence, not a likeness between two sequences.

The additive problem has a separate exception: (x-2^n) could equal its displayed divisor. Impose (x\equiv27\pmod{31}). The powers of 2 modulo 31 are {1,2,4,8,16}, and none of (p+2^n) for the six wheel primes is 27 mod 31. Thus the divisor is always proper. CRT gives the displayed progression, whose representative is coprime to its modulus. Dirichlet's theorem supplies infinitely many prime members.

The other sign is not obtained by a global phase change. At a prime of even order (d), changing the sign shifts its address by (d/2); the order-three clock at 7 has no opposite sign. The order-two and order-four shifts are incompatible with a single translation. More sharply, for **every** full one-sign cover from these six clocks, the opposite sign covers exactly one parity class, hence only 12 of the 24 slots. The finite replay below checks all 55,296 phase vectors. This is an obstruction for this precise support only.

## Exact automorphism and spectral comparisons

The archive's two normalized full covers (A=(0,1,0,7,3,23)) and (B=(0,1,0,11,3,7)) are interchanged by multiplication by 17 on the cyclic 24-clock, not by translation. This is a named member of (mathrm{Aut}(C_{24})cong C_2^3). At the next abstract automorphism step (mathrm{Aut}(C_2^3)=mathrm{GL}_3(2)) acts transitively on the seven nonidentities. Thus the chosen transition (17) cannot be recovered from the abstract first automorphism group alone. This is a direct marked/unmarked calculation, not a consequence about divergence from the [linked automorphism-tower manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf).

Let (u_A=m_A-1) and (u_B=m_B-1) be the indicators of the double-hit slots. They are reflected by (e\mapsto6-e). All scalar load moments and all two-point cyclic correlations agree. The first distinguishing oriented three-point statistic across a window of consecutive slots has width four:
[
\sum_e u(e)u(e+1)u(e+3)=1\ (A),\quad 0\ (B).
]
The reverse shape ({0,2,3}) gives 0 and 1. Thus even every polynomial moment of an unmarked load loses the marked phase; a joint observable recovers it in this example. This is the limited dictionary with [OpenAI's elliptic/symmetric-power preprint](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf): the local normalized symmetric-power trace at a good prime is the polynomial (U_m(a_p/(2\sqrt p))), so increasing the degree of a one-variable observable is not a substitute for a marked joint observable. The wheel does not imply a zero-location theorem or audit that paper's argument. The [official formalization scope](https://github.com/openai/math/blob/main/lean/docs/386.md) distinguishes the elliptic RH statement from the higher symmetric powers in the manuscript.

## Small replay
```js
const p=[3,5,7,13,17,241],d=[2,4,3,12,8,24],F=(1<<24)-1;
const pow=(k,p)=>{let x=1;while(k--)x=2*x%p;return x;};
const r=[0,1,2,7,7,3],x=34063633,m=346729110;
if(p.some((v,i)=>509203*pow(r[i],v)%v!==1)||
 x%11184810!==509203||x%31!==27||m!==31*11184810||
 p.some(v=>[1,2,4,8,16].some(h=>(v+h)%31===27)))throw Error("arithmetic");
for(let q=2;q*q<=x;q++)if(x%q===0)throw Error("example not prime");
const b=d.map(D=>Array.from({length:D},(_,a)=>{
 let z=0;for(let j=a;j<24;j+=D)z|=1<<j;return z;
}));
let covers=0;
function rec(i,X,Y){
 if(i===6){if(X!==F)return;covers++;
  if(Y!==0x555555&&Y!==0xaaaaaa)throw Error("opposite sign");return;}
 for(let a=0;a<d[i];a++)rec(i+1,X|b[i][a],Y|(d[i]%2?0:b[i][(a+d[i]/2)%d[i]]));
}
rec(0,0,0);if(covers!==48)throw Error(covers);
const U=(e,a)=>+(e%3===0)-+(e===15)+ +(e===a);
const T=(a,h,k)=>Array.from({length:24},(_,e)=>U(e,a)*U((e+h)%24,a)*U((e+k)%24,a)).reduce((u,v)=>u+v);
if(String([T(19,1,2),T(11,1,2),T(19,1,3),T(11,1,3),T(19,2,3),T(11,2,3)])!=="0,0,1,0,0,1")throw Error("3-point trace");
```
