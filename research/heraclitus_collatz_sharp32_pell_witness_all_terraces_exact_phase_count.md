# The sharp length-32 Collatz pair works on every spill terrace

[Riemann's exact cutoff and tape pair](https://github.com/eliottcassidy2000/math/blob/559fe5ecfbd75fc8280cc6d37c821e002a9dd6df/research/collatz-shared-seed-raw-square-joins-sharp-32.md) and [Hardy's independent replay](https://github.com/eliottcassidy2000/math/blob/f671ad9c63b6ff282cf53762a8ed17bcca8d123e/research/collatz-sharp-paired-square-join-horizon-32.md) prove that length 31 is excluded and length (32,32) survives. [Lagrange's norm exclusion](https://github.com/eliottcassidy2000/math/blob/d08dbd6ab63211b8df7c9b7954a773ba194336c9/research/collatz-shared-seed-square-joins-length31-norm-exclusion.md) gives complementary local certificates. I independently recovered the same winner before comparing results. The new extension describes **all phases for these two named tapes**, including every k≥7, not a second proof of the cutoff.

The seed is n=B−5, B=8^k m, m≡1 mod 8. For the two winning tapes write the common progression B=T+Qu, with
```
T = 6696954679525376, Q = 2^21 · 3486784401,
A = 15472074947559424 = 2^20 · p, p = 14755320499,
C = 14170034808480644, D = 21255052212720961.
```
The raw sums are A u+C and (3A/2)u+D, with 3C−2D=10. Thus set
```
(x_e,y_e) = [[5,4],[6,5]]^e (2,1),   e ∈ Z,
u = (x_e²−C)/A.
```
Discard finitely many small seeds below the positivity/first-meeting check. The second square is then exact, not a local survivor. The code below reconstructs both raw forms, both inverse tapes, and their height and reference-prefix checks. For separate rival-versus-rival meeting verification see [Hadamard's exact affine check](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-length-32-pell-witness-first-meetings-checked.md).

## Complete parameterization and exact phase count

1. There are only two positive reduced representatives for the conic. Put α=3x+y√6, so α times its conjugate is 30, and the step multiplies α by ε=5+2√6. Reduce into [√30,ε√30). In this interval 0<x<10 and y≥0 because 3x=(α+30/α)/2. The equation forces x even; direct inspection gives (2,1) and (6,7). The latter is the next step from (2,−1). Reversing e on the first orbit changes the sign of y for the second, which does not affect its square. Consequently e∈Z sees all positive square pairs on the conic (use the magnitude of y).
2. For k≥7 impose u≡u₀ mod J, J=2^(3k−18), where u₀ is obtained by solving `T/2^21 + (Q/2^21)u₀ ≡ 2^(3k−21) mod J`. This is precisely the original dyadic seed guard, not merely `2^21 | B`. The one congruence `x_e² ≡ C+A u₀ mod A J` supplies u and all its required dyadic marks.
3. At p the point has exact period N=p−1=14755320498. The four successful phases are 4920977179, 5666050279, 12298637428 and 13043710528. Modular powering checks their four distinct target points, and at most four points qualify because x²=C and then y²=(3C−10)/2. Period and primality are checked in the replay. Two phases are even, two odd.
4. At 2 put H=3k and t_e=x_e/2. The square condition becomes t_e²≡(C+A u₀)/4 mod 2^H; the target is 1 mod 8. Write ε^(2^j)=a_j+b_j√6. Doubling gives v₂(b_j)=j+1 and v₂(a_j−1)=2j+2. All t_e and y_e are odd. Hence t_(e+2^j)−t_e=(a_j−1)t_e+b_j y_e has valuation j+1. For j≥1, the change in t² has valuation j+2, because the sum of the two odd t values is 2 mod 4. Starting at H=3 both parities solve the condition. At each higher bit the two lifts in a fixed parity differ in exactly the bit being checked, yielding exactly one exponent per parity modulo P=2^(H−2). This uses the period of the **square test**, not the longer period of the whole residue vector.
5. CRT now combines each odd-prime phase with the unique dyadic phase of matching parity, since gcd(N,P)=2. Thus every k≥7 has exactly **four exponent classes modulo N·2^(3k−3)** for these two tapes. Arbitrarily large positive representatives give actual positive smaller rivals. For k=7 the modulus is **3868018736627712**, with phases **1396758314638357, 1421931636481045, 2201771712707992, 2226945034550680**. This is the primitive period of the acceptance set: its odd-prime phase set has no nonzero translation period on the cyclic group of order N (its order would divide gcd(N,4)=2, and translation by N/2 does not preserve it). Any period must therefore be even and preserve the unique dyadic class in each parity, so it must be a multiple of P as well.

This proves a named pair on every admissible terrace; it does not classify the other length-32 candidate tape pairs or show anything about first descent for arbitrary Collatz seeds.

## Replay: the published witness and its actual affine paths

```js
const R=2944409909n,r=3486784401n,Q=2n**21n*r;
const A=15472074947559424n,C=14170034808480644n,
      B=23208112421339136n,D=21255052212720961n;
const exp=1396758314638357n;
const mod=(x,m)=>((x%m)+m)%m;
function inv(x,m){
  let [r,s,a,b]=[x,m,1n,0n];
  while(s){const q=r/s;[r,s,a,b]=[s,r-q*s,b,a-q*b];}
  if(r!==1n)throw Error("inverse");return mod(a,m);
}
const B0=2n**21n*mod(R*inv(2n**21n,r),r);
const mm=8n*A;
const mul=([a,b],[c,d])=>[mod(a*c+6n*b*d,mm),mod(a*d+b*c,mm)];
let u=[1n,0n],v=[5n,2n];
for(let e=exp;e;e>>=1n){if(e&1n)u=mul(u,v);v=mul(v,v);}
const X=mod(2n*u[0]+2n*u[1],mm),Y=mod(6n*u[1]+u[0],mm);
if(X!==42399769442306078n||Y!==110808148362262689n||
   mod(X*X-C-3n*A,mm)!==0n||mod(3n*X*X-2n*Y*Y,mm)!==10n||
   (B0+3n*Q)/(2n**21n)%8n!==1n||3n*A!==2n*B||3n*C-2n*D!==10n)throw Error("Pell CRT");
const root=[1n,-5n,1n],y1=[3n,-14n,2n],y2=[9n,-40n,4n];
const tapes=["00100011011011011111111111001011","00001011111111101111111100001011"];
const diff=([a,b,c],[d,e,f])=>[a*f-d*c,b*f-e*c];
const bound=1n<<100n, positive=([a,b])=>a>0n&&a*bound+b>0n;
for(const [i,y] of [y1,y2].entries()){
 let n=y;
 const all=[y];
 for(const bit of tapes[i]){
   let [a,b,c]=n;n=bit==="0"?[2n*a,2n*b,c]:[2n*a,2n*b-c,3n*c];all.push(n);
 }
 let [a,b,d]=n,[p,q,t]=y;
 if((a*t+p*d)*Q!==[A,B][i]*d*t||((a*t+p*d)*B0+b*t+q*d)!==[C,D][i]*d*t)throw Error("affine raw");
 if((a*B0+b)%d||(a*Q)%d)throw Error("ternary guard");
 if(!positive(diff(n,[0n,0n,1n]))||!positive(diff(root,n)))throw Error("height");
 for(const z of all.slice(1))for(const w of (i?[root,y1,y2]:[root,y1])){
   const [s,t]=diff(z,w);
   if(s===0n?t===0n:(t<0n?-t:t)>=bound)throw Error("possible earlier meeting");
 }
}
if(B0!==6696954679525376n)throw Error("progression");
```

Since x grows by at least a factor of five per positive Pell step and the certified exponent is greater than 100, its B exceeds 2^100. The affine height and no-early-reference assertions thus apply. The final inverse numerator is integral for all B on the marked progression; if a denominator 3-power had failed at an earlier reverse step, multiplication by 2 and subtraction of integers at subsequent steps could not clear it. Hence the entire reverse path is integral. A 0 move outputs an even predecessor; a legal 1 move outputs an odd predecessor. The first move of each tape is 0, while both reference incoming edges are odd-predecessor edges, establishing freshness.

## Replay: all terrace phases via bit lifting, not a Pell orbit scan

```js
function phaseCensus(){

const p=14755320499n,N=p-1n, A=2n**20n*p,C=14170034808480644n;
const T0=6696954679525376n,Q=2n**21n*3486784401n;
const mod=(x,m)=>(x%m+m)%m;
function inv(x,m){let [r,s,a,b]=[x,m,1n,0n];while(s){const q=r/s;[r,s,a,b]=[s,r-q*s,b,a-q*b]}if(r!==1n)throw Error("inverse");return mod(a,m);}
function point(e,m){
 const mul=([a,b],[c,d])=>[mod(a*c+6n*b*d,m),mod(a*d+b*c,m)];
 let x=[1n,0n],y=[5n,e<0n?-2n:2n];if(e<0n)e=-e;
 for(;e;e>>=1n,y=mul(y,y))if(e&1n)x=mul(x,y);
 return [mod(2n*x[0]+2n*x[1],m),mod(x[0]+6n*x[1],m)];
}
const prime=p=>{if(p<2n)return false;for(let q=2n;q*q<=p;q++)if(p%q===0n)return false;return true;};
const factors=[2n,3n,1523n,1614721n];
if(!prime(p)||factors.some(x=>!prime(x))||factors.reduce((a,b)=>a*b)!==N)throw Error("factorization");
const initial=e=>String(point(e,p))==="2,1";
if(!initial(N)||factors.some(q=>initial(N/q)))throw Error("period");
const ep=[4920977179n,5666050279n,12298637428n,13043710528n];
const pairs=ep.map(e=>point(e,p));
if(new Set(pairs.map(String)).size!==4||pairs.some(([x,y])=>mod(x*x-C,p)!==0n||mod(3n*x*x-2n*y*y-10n,p)!==0n))throw Error("odd gate");
const out=[];
for(let k of [7n,8n,9n,12n,20n,50n]){
 const H=3n*k,J=1n<<(H-18n),u0=mod(((1n<<(H-21n))-T0/(1n<<21n))*inv(Q/(1n<<21n),J),J);
 const P=1n<<(H-2n),aa=(C+A*u0)/4n;
 let phase=[0n,1n];
 for(let h=4n;h<=H;h++){
  const m=1n<<h,old=1n<<(h-3n);
  phase=phase.map(e=>{
   const candidates=[e,e+old].filter(f=>{const x=point(f,2n*m)[0]/2n;return mod(x*x-aa,m)===0n;});
   if(candidates.length!==1)throw Error("2-adic lift");return candidates[0];
  });
 }
 const period=P*N/2n, M=A*J;
 const exps=ep.map(q=>{
  const s=phase[Number(q%2n)];
  const e=mod(q+N*mod(((s-q)/2n)*inv(N/2n,P/2n),P/2n),period);
  if(mod(point(e,M)[0]**2n-C-A*u0,M)||mod(point(e+period,M)[0]**2n-C-A*u0,M))throw Error("CRT");
  return e;
 }).sort((a,b)=>a<b?-1:a>b?1:0);
 out.push([k,u0,P,period,phase,exps].map(String));
}
return out;
}
const a=phaseCensus();
if(a[0][3]!=="3868018736627712"||
   a[0][5]!=="1396758314638357,1421931636481045,2201771712707992,2226945034550680")throw Error("k=7 census");
```
