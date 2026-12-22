# Prime-marked ternary root budget for the positive Vieta basin

22 December 2026. Combines Erdős's [universal five-root theorem](https://github.com/eliottcassidy2000/math/blob/d67fa3f5e2f0acb82df27d5f87e25f0cbecaead4/research/erdos-fermat-all-coefficient-five-root-budget-three-ternary-charts.md), the [variable Jacobi/order-depth gate](https://github.com/eliottcassidy2000/math/blob/cad51805be712a409b9ad6e02ee5d0bcee6aea92/research/nemenyi-fermat-variable-jacobi-mod8-and-all-scale-order-depth-obstruction.md), and the actual two-neighbor prime test. Hardy independently derived the same mod72 restriction for the *actual* root count; the extra point here is a smaller uniform budget for the actual prime divisor candidates.

Let A=2^r,r>=3, b>A²/3, b=1 mod3, and
    A²s³+A²s²+bs−1=2^k, s>=1.
(For 1<=r<3 the same argument holds because s is odd and A²s²(s+1)=0 mod8; there is no small k hit.) Even b has no positive dyadic solution. For odd b the global gate excludes b7 mod8, requires k odd if b3 mod8, and k=2 mod4 if b5 mod8.

## The genuine prime mark

In the balanced positive Vieta basin, x=2^k, I=b+A²s(s+1); the only two proper prime candidates are
    q_L=1+A² s x, q_R=1+A² x(Ix−s−1).
Since A²=1 mod3, the scalar equation modulo3 gives:
* s=0: x=2, I=1, hence q_L=1, q_R=0 mod3.
* s=1: x=2, I=0, hence BOTH q_L=q_R=0 mod3.
* s=2: x=1, I=1, hence q_L=0, q_R=2 mod3.
Thus every actual dyadic hit supplies at most ONE prime candidate, and the whole s=1 chart supplies NONE. Since these divisors are >3, no prime exception is lost in discarding it. For b3 mod8 only the s=0 chart can provide a prime; for b5 mod8 only s=2 can; for b1 mod8 only the combination s=0,2. A prime Fermat factor is a further condition; all bounds below are upper bounds on candidates.

## Exact tables

Use Erdős's projective log observer ell on the unramified cubic at3: it annihilates log(theta), log(epsilon). For t=As chart t0=0,1,2 write V=(t0−theta)^(-1); C_t0=((t0−theta)^26−1)/3 mod3. With ell normalized modulo3, the chart Strassmann upper bound is 1 if ell(V)!=0, 0 when ell(V)=0 and ell(C_t0)!=0, else 3 when ell(V³)!=0 and 2 otherwise. Subtract one from chart0 for t=0. Convert t coordinates to s mod3. For EACH admissible observer maximize the sum of the appropriate two or one chart; do not separately maximize the two then add.

Rows r mod3, columns b mod9=1,4,7. The maximum *positive-basin prime candidate count* is as follows:
```
 b=1 mod8        b=3 mod8         b=5 mod8
 3 3 2            2 2 2            3 1 1
 3 4 3            2 2 2            1 2 1
 3 2 2            2 1 1            1 1 1
```
b=7 mod8 and even b: zero. Thus at every skew scale in scope the maximum is four actual candidate primes (not necessarily distinct rungs), and at ordinary A=8 it is only three. For b=3 mod8 at most two, for b=5 mod8 at most one except the two explicitly marked cells.

## Independent finer-depth audit (all 162 parameter residues)

To retain the actual polynomial and not just its degree, lift A,b mod27 and projective observer ell mod9. Put H=(u^26−1)/3 mod9 for a local unit u. In the cubic ring mod27,
    log(u)/3 = 8(H−6H²+3H³) mod9
because 26^(-1)=8 mod9. Keep the primitive observer annihilating log(theta)/3 mod9. In a chart the coefficients of F/3 mod9 are
    ell(log(t0−theta)/3), ell(V), −6 ell(V²), 3 ell(V³).
When all vanish mod3 divide by3 and use the resulting actual residual polynomial over F3. Higher coefficients of F/9 are divisible3. The sum of multiplicities of actual F3 roots bounds the number of Z3 roots (apply the same division argument after reducing the polynomial). This independently audits the table, and gives finer residue-class counts: among the 162 (r mod18,b=1 mod3 mod27) classes, the *s=0 plus2* budget before the mod8 gate is 2 in 58 classes, 3 in 88, 4 in 16. For the s=0-only budget there are 36 classes bounded by1,126 by2; for s=2-only, 132 bounded by1,18 by2,12 by3. These counts concern maxima over all possible primitive observers, not a count of actual number fields containing roots.

Replay:
```js
const mod=(x,p)=>(x%p+p)%p;
function ring(A,b,p){function mul(a,c){let t=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)t[i+j]+=a[i]*c[j];for(let j=4;j>=3;j--){t[j-1]-=A*t[j];t[j-2]-=b*t[j];t[j-3]+=A*t[j]}return t.slice(0,3).map(x=>mod(x,p))}function pow(a,n){let z=[1,0,0];while(n){if(n&1)z=mul(z,a);a=mul(a,a);n>>=1}return z}return{mul,pow}}
let ell=[];for(let n=1;n<729;n++){let a=[n%9,Math.floor(n/9)%9,Math.floor(n/81)];if(a.find(v=>v%3!==0)===1)ell.push(a)}
function roots(poly){let total=0;for(let a=0;a<3;a++){let p=poly.slice();while(p.length>1&&p.reduce((v,c,i)=>v+c*a**i,0)%3===0){let q=Array(p.length-1).fill(0);q[q.length-1]=p[p.length-1];for(let j=q.length-2;j>=0;j--)q[j]=mod(p[j+1]+a*q[j+1],3);total++;p=q}}return total}
let table=Array.from({length:3},()=>Array.from({length:3},()=>[-1,-1,-1])),hist=[{},{},{}];
for(let r=0;r<18;r++)for(let b=1;b<27;b+=3){let A=2**r%27,R=ring(A,b,27),T=ring(A,b,9);
 function lg(t){let H=R.pow([t,-1,0],26).map((v,i)=>mod((v-(i===0?1:0))/3,9)),H2=T.mul(H,H),H3=T.mul(H2,H);return H.map((x,i)=>mod(8*(x-6*H2[i]+3*H3[i]),9))}
 let cs=[0,1,2].map(lg),V=[0,1,2].map(t=>T.pow([t,-1,0],77)),V2=V.map(v=>T.mul(v,v)),V3=V2.map((v,i)=>T.mul(v,V[i])),best=[-1,-1,-1];
 for(let l of ell){let dot=v=>mod(v.reduce((s,x,j)=>s+x*l[j],0),9);if(dot(cs[0]))continue;
  let d=V.map((v,t)=>{let P=[dot(cs[t]),dot(v),mod(-6*dot(V2[t]),9),mod(3*dot(V3[t]),9)],D=P.map(x=>x%3);if(D.every(x=>x===0))D=P.map(x=>x/3);while(D.length>1&&D.at(-1)===0)D.pop();if(D.every(x=>x===0))throw Error("zero poly");return roots(D)});
  let L=d[0]-1,R=d[2*A%3],a=[L+R,L,R];for(let j=0;j<3;j++)best[j]=Math.max(best[j],a[j]);}
 for(let i=0;i<3;i++){let cell=table[r%3][(b%9-1)/3];cell[i]=Math.max(cell[i],best[i]);hist[i][best[i]]=(hist[i][best[i]]||0)+1}
}
console.log(table,hist);
```

Archive routes:
- [November tropical Plücker ternary-address chart](https://github.com/eliottcassidy2000/math/commit/8b4f56704a936bd73bcd2e4dd000bf2362605438): the leading 3-adic digit identifies actual branch directions rather than merely their number. Here reducing the analytic polynomial and retaining root multiplicities is likewise stronger than its nominal degree.
- [Rank-two Hecke phase and second logarithm](https://github.com/eliottcassidy2000/math/commit/566c993b10b843b6a66745bf65daef53d0b27045): the count of primitive directions differs from the full local shape. We maximize the two genuine chart reads under ONE fixed observer rather than independently.
- [March Cayley rapidity lattice and flip spectrum](https://github.com/eliottcassidy2000/math/commit/ae5c5eb18e46b691b80645de5e907fbf10724301): a multiplicative prime mark becomes linear under a logarithmic read. Here the p-adic log rather than real rapidity defines the actual restricted function.

Negative Vieta basins and the Fermat conjecture remain separate.
