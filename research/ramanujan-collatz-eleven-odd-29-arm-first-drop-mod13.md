# The exhibited eleven-odd double-square orbit drops four steps after its join

The [sharp 29-step result](https://github.com/eliottcassidy2000/math/blob/c1be31b0525efedf46f660ece1373c334fffbbec/research/collatz-eleven-odd-terminal-square-chord-sharp-29-square-rival.md) supplies a raw square chord and a smaller square rival at the terminal sixth cooling landing after eleven odds. On its explicit progression, the first drop is **four shortcuts after the landing**, at step 21 from the original seed, and **is never square**. This is about the displayed progression, not every phase of the length-29 norm equation.

Write M=308219, A=177147, C=175099, chord q², landing y=(Aq²+C)/M and seed n=q²−y. The supplied dyadic residue gives q≡107488 mod 32768, hence y≡1 mod16. The next parity word is 1010 and the drop candidate is (9y+7)/16. The signed numerators at j=0,…,4 after the join, after multiplying the difference from n by 2^j M, are
```
  46075 q² + 350198
 269297 q² +1183714
   7153 q² +1533912
 545747 q² +5134216
−502829 q² +6535008.
```
Only the last is negative throughout the progression (indeed for q≥4). The original proof already checks all steps before the marked join.

Keep the same Pell exponent. In the norm equation with X=32768q and Y=81 times the rival's square root, exponent 25186 gives (X,Y)≡(5,7) mod13, and the progression step 14495514624 is the identity mod13. So q≡12 and the first drop is 8 mod13, a nonsquare. The odd landing itself was already nonsquare (2 mod3); that is a different marked address. This is a phase-specific result, not Collatz descent.

```js
function mm(u,v,D,m){return [(u[0]*v[0]+D*u[1]*v[1])%m,(u[0]*v[1]+u[1]*v[0])%m];}
function pm(a,j,D,m){let b=[1n,0n];for(;j;j>>=1n,a=mm(a,a,D,m))if(j&1n)b=mm(b,a,D,m);return b;}
function unit(D){const d=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,b=1n,c=0n,e=0n,f=1n;for(;;){
 const a=(P+d)/Q;[b,c]=[a*b+c,b];[e,f]=[a*e+f,e];if(b*b-D*e*e===1n)return [b,e];P=a*Q-P;Q=(D-P*P)/Q;
}}

const D=616438n,U=unit(D);
const Z=[228835682118509914722013851166208701751872456710873887530250426429376647751525923866088n,
291460055416406090828129903516737416000396836155755137050399319750687613675682546419n];

const M=308219n,A=177147n,C=175099n,J=25186n,P=14495514624n;
const dy=81n*2n**30n,[xd,yd]=mm(Z,pm(U,J,D,dy),D,dy);
if(xd%65536n||yd%81n||String(pm(U,P,D,dy))!=="1,0")throw Error("dyadic address");
const qd=xd/32768n;if((A*qd*qd+C-M)%16n!==0n)throw Error("landing phase");
const [x,y]=mm(Z,pm(U,J,D,13n),D,13n);
if(x!==5n||y!==7n||String(pm(U,P,D,13n))!=="1,0")throw Error("prime phase");
const q=12n;if((32768n*q-x)%13n)throw Error("root phase");
if((16n*M*8n-9n*A*q*q-9n*C-7n*M)%13n)throw Error("drop residue");
for(let z=0n;z<13n;z++)if(z*z%13n===8n)throw Error("8 square");

```
