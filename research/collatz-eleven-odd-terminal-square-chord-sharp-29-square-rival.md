# Eleven odds, six halvings: a sharp 29-step fresh square rival

This answers the mixed-arm question on the [eleven-odd, six-halving terminal square-chord phase](https://github.com/eliottcassidy2000/math/blob/b78ee24ccf0fd1a5edf0a3dd23da76b640e135a2/research/ramanujan-collatz-cooling-chord-complete-crt-gate.md) for the 3n+1 shortcut. A smaller square source does reach that odd landing in **29** steps, with a different final edge, for infinitely many actual integral lifts. **No** such rival exists through **28** steps on any lift of this phase. The square chord is the sum of the original seed and the landing, not a square on the original seed or on its drop.

## Keep the two square marks on the same lift

Write the chord as q² with q even. Put M=308219, A=177147 and C=175099. The source formula is
```
m=(64q²+65)/M,    n=2048m−1,    y=(Aq²+C)/M,    n+y=q².
```
The even roots modulo 2M are 24502 and 591936, by direct enumeration. Any positive root gives m odd, eleven initial odds and a terminal sixth halving. Here y>n since A>M/2 and C>0. The initial odds are increasing and the cooling steps decrease monotonically down to y, so the marked source has not dropped.

A reverse prefix of length h sends y to (H y−c)/F, where H=2^h and F=3^(number of odd inverses). Start with an odd inverse for a fresh edge; the original incoming edge is even. The update for an even inverse is (H,F,c)→(2H,F,2c), for an odd inverse it is (2H,3F,2c+F). At every node
```
F M · (rival−n) = [(H+F)A−FM] q² + (H+F)C−Mc.
```
If its slope is nonnegative and the value at the smallest q is nonnegative, there is no smaller source at that node. Do not discard descendants by this height filter.

For prefix integrality use H A q²+H C−Mc modulo F. If F divides HA, its constant must vanish modulo F. Otherwise require divisibility by A then test the valuation parity and square unit condition of the resulting q² congruence modulo F/A. A failed prefix cannot be repaired by more inverses. For a square source, remove the trailing even inverse steps (their number must be even, since each doubles the preceding odd value); the remaining odd value must be 1 mod 8. The even q has q²≡0 or 4 mod 8, so this test also uses the same root. Further square congruences are necessary conditions on the single equation
```
H A q²−F M w²=Mc−HC.
```
Through length 28 just one word survives these tests. After square factors are removed its norm is
```
X²−924657 Y²=71·2593·7193.
```
At 2593, 924657 is nonsquare and the right has valuation one. Every nonzero value of X²−924657Y² has even valuation at that prime, so this last word fails.

## The real square rival at 29

The reverse word is `OEEOEEEOOEOOEOOEOOEOOOOOOOOEO` with O odd inverse and E even. It has 19 odd inverses and c=2472909421. The norm is
```
X²−616438Y²=7543928026,   X=32768q,   Y=81w.
```
Let ε be the least positive norm-one unit greater than one in Z[√616438]. A solution Z is the 85-digit pair in the replay. I found it by the [LMM continued-fraction procedure](https://cjhb.site/Files.php/Books/math/B3.4/pell.pdf), but the existence certificate only needs to verify its norm and an explicit unit power. Use
```
X+Y√616438 = Z ε^j,    j≡25186 (mod 14495514624),    j≥25186.
```
Modulo 81·2^30, the state at j=25186 is (3522166784,46873084131), so X is divisible by 2^16 and Y by 81. The period step is the identity modulo that modulus. Thus q is even and w mod 2^30 is 578680051. Running the square of this residue forward spells `10111111110110110110110001001` and ends odd; this decides the exact 29-step parity word for every actual w in the progression. The norm equation modulo M gives 64q²+65≡0 mod M, so n is integral and both trajectories land at that same y. The rival is positive and smaller: the slope and intercept in the height formula are both strictly negative for this word. Since ε>1 the states are distinct and grow, giving infinitely many seeds. The exponent is a reproducible witness, not a claim of smallest seed.

## Three older mechanisms used

- [Eisenstein norm screen](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/05-knowledge/results/lagrange_sunrise_integer_ratios_global_eisenstein_norm_sieve_20261212.md): an inert-prime valuation can veto a genuine rational configuration. Here it removes the last 28-step equation after all cheaper modular checks.
- [Binary address inverse](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/05-knowledge/results/prime_packing_inverse_20261116/README.md): retain the literal word rather than replacing its address by an independently chosen residue. The Pell congruence certifies the same forward word.
- [Odd-square Berggren chart](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/01-canon/theorems/THM-3756-odd-square-ordinal-berggren-affine-descent.md): quadratic marks can produce affine height inequalities after a coordinate change. The two protocols share that move, not their dynamics.

## Standalone exact replay

```js
const A=177147n,M=308219n,C=175099n,min=24502n;
function possible(H,F,c){const Z=H*C-M*c,P=H*A;
 const m=P%F===0n?F:A;
 if(Z%m!==0n)return false;
 if(m===F)return true;
 let J=F/A, N=-Z/A, s=0;while(J%3n===0n&&N%3n===0n){J/=3n;N/=3n;s++;}
 return J===1n || (!(s%2) && ((N%3n+3n)%3n)* (H%3n)%3n===1n);
}
function smallPrime(P,R,N){
 for(const d of [9,27,81,5,25,125,7,49,11,121,13,169,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,197,1021]){
  const m=BigInt(d),p=Number(P%m),r=Number(R%m),n=Number((N%m+m)%m);
  const all=new Set();for(let q=0;q<d;q++)all.add(p*q*q%d);
  let ok=false;for(let w=0;w<d;w++)if(all.has((n+r*w*w)%d)){ok=true;break;}
  if(!ok)return d;
 }return 0;
}
function scan(limit){
const out=[], toss={}, counts={};let visited=0;
function go(h,H,F,c,code,tail){
 visited++;
 if(!possible(H,F,c))return;
 const slope=(H+F)*A-F*M,offset=(H+F)*C-M*c;
 if(!(h in counts))counts[h]=[0,0,0];counts[h][0]++;
 if(slope<0n||slope*min**2n+offset<0n){
  counts[h][1]++;
  if(tail%2===0){
   const div=1n<<BigInt(tail),Z=(H*C-M*c)/div, P=H*A/div, R=F*M;
   if([0n,4n].some(q2=>((Z+q2*P-R)%8n===0n))){
    counts[h][2]++;
    const j=smallPrime(H*A,F*M,M*c-H*C);
    if(!j)out.push([h,code,String(H*A),String(F*M),String(M*c-H*C)]);
    else toss[j]=(toss[j]??0)+1;
   }
  }
 }
 if(h===limit)return;
 go(h+1,H*2n,F,c*2n,code+"E",tail+1);
 go(h+1,H*2n,F*3n,c*2n+F,code+"O",0);
}
go(1,2n,3n,1n,"O",0);
return {out,toss,counts,visited};
}
function mm(u,v,D,m){return [(u[0]*v[0]+D*u[1]*v[1])%m,(u[0]*v[1]+u[1]*v[0])%m];}
function pm(a,j,D,m){let b=[1n,0n];for(;j;j>>=1n,a=mm(a,a,D,m))if(j&1n)b=mm(b,a,D,m);return b;}
function unit(D){const d=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,b=1n,c=0n,e=0n,f=1n;for(;;){
 const a=(P+d)/Q;[b,c]=[a*b+c,b];[e,f]=[a*e+f,e];if(b*b-D*e*e===1n)return [b,e];P=a*Q-P;Q=(D-P*P)/Q;
}}

const result=scan(29), words=result.out;
if(words.length!==2||words[0][0]!==28||words[1][0]!==29)throw Error("short-list");
const p=2593n;for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("not prime");
if((71n*p*7193n)%(p*p)===0n)throw Error("norm valuation");
for(let v=0n;v<p;v++)if((v*v-924657n)%p===0n)throw Error("split");
const D=616438n,U=unit(D);
const Z=[228835682118509914722013851166208701751872456710873887530250426429376647751525923866088n,
291460055416406090828129903516737416000396836155755137050399319750687613675682546419n];
if(Z[0]*Z[0]-D*Z[1]*Z[1]!==7543928026n)throw Error("norm");
const m=81n*2n**30n;
const [X,Y]=mm(Z,pm(U,25186n,D,m),D,m);
if(X!==3522166784n||Y!==46873084131n||X%65536n||Y%81n)throw Error("mark");
if(String(pm(U,14495514624n,D,m))!=="1,0")throw Error("clock");
let z=(Y/81n)**2n,word="";
for(let i=0;i<29;i++){const o=z%2n;word+=String(o);z=(z*(o?3n:1n)+o)/2n;}
if(z%2n!==1n||word!=="10111111110110110110110001001")throw Error("word");
if(words[1][1]!==[...word].reverse().map(x=>x==="1"?"O":"E").join(""))throw Error("address");
console.log("sharp 29, explicit infinite progression");
```
