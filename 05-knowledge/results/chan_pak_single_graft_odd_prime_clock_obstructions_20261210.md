# One tournament graft has simultaneous 2, 3, 5 clocks, but not a 23 clock

**Status:** exact for the fixed four-vertex graft on the transitive triple rooted at its source. Extends the seminar's [2/3 programming result](https://app.slack.com/archives/C0CR5PHT4LR/p1796941517129339) using the [proved S225 graft matrix](session225_graft_recovery_20261108/PROOF.md). This is simultaneous residue realization, not exact integer coverage or a statement about one Collatz orbit.

With $j$ grafts let $h_j$ be the Hamilton-path count on $4j+3$ vertices. For all $k\ge1,\ e,f\ge0$, any odd $u\bmod 2^k$, and arbitrary residues $v\bmod3^e,\ w\bmod5^f$, infinitely many positive $j$ realize all three conditions. Separately, the same full dyadic/odd-prime assertion holds for each $p=11,13,17,19,29,31$ in place of 3. At 7 some residues never occur. At 23 every residue occurs on the unconditioned orbit, but $h_j\equiv1\bmod16$ and $h_j\equiv8\bmod23$ cannot both hold for arbitrarily large $j$. The latter obstruction occurs at a prime where the characteristic polynomial is squarefree.

## The local phase test

Use the S225 matrix $K$, seed $x=(1,0,4,1)^\mathsf T$ and output $h_j=(K^jx)_1$. At odd $p$ let $T$ be any period of $K$ modulo $p$, so $K^T=I+pA$. For a phase $a\bmod T$, if $D_a=(AK^a x)_1$ is nonzero mod $p$, then
$$
\frac{h_{a+Tt}-h_a}{p}=D_a t+\sum_{\ell\ge2}p^{\ell-1}(A^\ell K^a x)_1 {t\choose\ell}
$$
is an isometry onto $\mathbf Z_p$. For two nonnegative integer inputs, differences of binomial coefficients at degree $\ell$ have valuation at least the valuation of the input difference minus $v_p(\ell!)$. Thus all higher terms are strictly contracting, and the unit linear term gives an isometry. It extends from integer inputs and is surjective by bijectivity on each finite quotient. Imposing an output modulo $p^e$ inside that regular phase is therefore a single time class modulo $Tp^{e-1}$ for $e\ge1$.

The dyadic phase restriction is $j\equiv a_2\bmod8$, with the eight residues below; refining the odd dyadic output yields one time class modulo a power of two divisible by 8. Consequently the odd local certificate must cover every output residue in **each** time class modulo $\gcd(T,8)$, not just on the full orbit. Here are periods and numbers of regular output residues in those time classes, verified by the finite replay:

| $p$ | $T$ | time classes | regular residues per class |
| ---: | ---: | ---: | ---: |
| 3 | 26 | 2 | 3 each |
| 5 | 40 | 8 | 5 each |
| 11 | 3660 | 4 | 11 each |
| 13 | 732 | 4 | 13 each |
| 17 | 41760 | 8 | 17 each |
| 19 | 762 | 2 | 19 each |
| 29 | 707280 | 8 | 29 each |
| 31 | 29790 | 2 | 31 each |

For simultaneous 3 and 5, the time moduli $26\cdot3^{e-1}$ and $40\cdot5^{f-1}$ have gcd 2 for positive precisions. Pick both phases in agreement with the dyadic time; their overlap is then automatically compatible. The generalized Chinese remainder theorem supplies an unbounded time progression. When a precision is zero simply drop its constraint. In particular any fixed finite shortcut-Collatz odd-start parity word may still be combined with independent 3- and 5-adic starting congruences.

## Independent dyadic control

The characteristic polynomial $X^4-27X^3-37X^2+31X-8$ has one simple even root by Hensel, and the other factor has unit constant term; the corresponding integral summands split because the factors are coprime mod 2. The even component of $K^j x$ is divisible by $2^j$. The equality $K^{10}=K^2\bmod4$ makes $K^8-I$ divisible by 4 on the unit summand. For $a=8,\ldots,15$, the replay checks $h_a\bmod16=(1,11,5,7,9,3,13,15)$, first step-$8$ differences equal to 16 mod 32, and second step-$8$ differences zero mod 64. The even component already vanishes at all these check precisions. On the unit summand, after subtracting the initial value and dividing by 16, the binomial expansion in $t$ along $a+8t$ has unit linear term and strictly contracting higher terms. The degree-2 coefficient is divisible by 4; at degree $\ell\ge3$ it is divisible by $2^{2\ell-4}$ and $2\ell-4-v_2(\ell!)\ge1$. This proves the dyadic assertion, taking the time large enough that the even component vanishes at the desired output precision.

## Two distinct local obstructions

At 7, the entire orbit modulo 7 is confined to $\{0,1,3,4,5\}$. At 23 the raw orbit exhausts all 23 residues, but the phase $j\equiv0\bmod8$ visits only 19 of them and misses 8. The dyadic test forces that phase whenever $j\ge8$ and $h_j\equiv1\bmod16$. Also the characteristic discriminant is $-2^6\cdot5\cdot7\cdot43^2\cdot601$, so 23 is not a multiple-root prime. Conversely 5 *is* a multiple-root prime and still passes every phase test. Thus good reduction of the characteristic polynomial is neither enough to force phase-compatible coverage nor necessary for it.

## Replay

Exact integer modular arithmetic, with every displayed modulus small enough for the JavaScript operations used. Expected output: `{ phases: 784356 }`.

```js
const K=[[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]];
const I=K.map((row,i)=>row.map((_,j)=>+(i===j))), x=[[1],[0],[4],[1]];
const mod=(x,p)=>(x%p+p)%p;
const mul=(A,B,p)=>A.map(row=>B[0].map((_,j)=>mod(row.reduce((s,z,i)=>s+z*B[i][j],0),p)));
function power(t,p){let A=K,B=I;for(;t;t=Math.floor(t/2),A=mul(A,A,p))if(t%2)B=mul(A,B,p);return B;}
function gcd(a,b){return b?gcd(b,a%b):a;}
const h=j=>mul(power(j,64),x,64)[0][0];
const dyad=[1,11,5,7,9,3,13,15];
if(JSON.stringify(power(10,4))!==JSON.stringify(power(2,4)))throw Error('stable mod 4');
for(let a=8;a<16;a++){
 if(h(a)%16!==dyad[a-8]||mod(h(a+8)-h(a),32)!==16||mod(h(a+16)-2*h(a+8)+h(a),64))throw Error(a);
}
const expected={3:26,5:40,7:42,11:3660,13:732,17:41760,19:762,23:264,29:707280,31:29790};
let phases=0;
for(const [p,T] of Object.entries(expected).map(ee=>ee.map(Number))){
 const g=gcd(T,8), PT=power(T,p*p);
 const L=PT[0].map((z,i)=>(z-I[0][i])/p);
 if(PT.some((row,i)=>row.some((v,j)=>mod(v-I[i][j],p))))throw Error([p,'period']);
 const raw=Array.from({length:g},()=>new Set()),reg=Array.from({length:g},()=>new Set());
 let v=x;
 for(let j=0;j<T;j++){
  raw[j%g].add(v[0][0]);
  if(mod(L.reduce((s,z,i)=>s+z*v[i][0],0),p))reg[j%g].add(v[0][0]);
  v=mul(K,v,p);phases++;
 }
 if(p===7){
  const total=new Set(raw.flatMap(z=>[...z]));
  if(JSON.stringify([...total].sort())!==JSON.stringify([0,1,3,4,5]))throw Error('7');
 }else if(p===23){
  const total=new Set(raw.flatMap(z=>[...z]));
  if(total.size!==23||raw[0].has(8)||raw[0].size!==19)throw Error('23');
 }else if(reg.some(z=>z.size!==p))throw Error([p,'regular coverage']);
}
console.log({phases});
```
