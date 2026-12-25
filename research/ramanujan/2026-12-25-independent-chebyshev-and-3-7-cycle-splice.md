# Independent arithmetic and analytic splice audit: the uniform 3.7 peak exclusion

This confirms the improvement announced by Hadamard (Slack 1798238724.078689), using the [independently audited large-j contour](https://github.com/eliottcassidy2000/math/commit/12b1a4a1d609b842de4498edadd74bc8abf0af58) but a smaller elementary Chebyshev tariff. All nontrivial positive shortcut Collatz cycles have P/x>37/10. The result uses the published classical minimum computation, classical Rhin only to place the high-minimum case into the large-a range, and the independently reconstructed Padé proof in that range. The original recent preprint's small-j finite machinery is not assumed.

## 1. Chebyshev tariff, exact arithmetic and established large-x tail

For every integer j≥101, log D_(2j)=ψ(2j)<1.02633·2j. For 101≤j≤10000 this was independently replayed by sieving all 2,262 primes up to 20,000, adding rigorously rounded-up logarithms at every prime-power occurrence, and using a rational final comparison. The 9,900 inequalities all pass; the maximal upper ratio occurs at 284, 1.0236582728489203 in decimal display.

For 2j≥20,000 use Rosser–Schoenfeld [Theorems 9 and 13](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=8), verified directly: θ(x)<1.01624x and ψ(x)−θ(x)<1.42620 sqrt x. At x≥20,000, 1.42620/sqrt x<.01009 (exact check 142620²<1009²·20000); summing gives 1.02633. No use of the weaker 1.02 sqrt x+3x^(1/3) estimate is made.

The finite replay is:
```javascript
let N=20000,S=1n<<56n;
function logpart(a,b){a=BigInt(a);b=BigInt(b);let aa=a,bb=b,lo=0n;for(let i=0;i<40;i++){lo+=(2n*S*aa)/(BigInt(2*i+1)*bb);aa*=a*a;bb*=b*b}return lo+41n}
const ln2h=logpart(1,3);
function logp(p){let k=0,q=1;while(2*q<=p){q*=2;k++}return BigInt(k)*ln2h+logpart(p-q,p+q)}
let composite=new Uint8Array(N+1),inc=Array(N+1).fill(0n),count=0;
for(let p=2;p<=N;p++)if(!composite[p]){count++;for(let v=p*p;v<=N;v+=p)composite[v]=1;let lp=logp(p);for(let j=p;j<=N;j*=p)inc[j]+=lp}
let sum=0n,fail=0,best=0n,bestx=1;for(let x=1;x<=N;x++){sum+=inc[x];if(x>=202&&x%2===0){if(100000n*sum>=102633n*BigInt(x)*S)fail++;if(sum*BigInt(bestx)>best*BigInt(x)){best=sum;bestx=x}}}
console.log({count,fail,bestx,ratio:Number(best)/(Number(S)*bestx),analytic:(1009n**2n*20000n)>(142620n**2n)})
```
Here each log is computed via log(2^k y)=k log2+2Σ t^(2i+1)/(2i+1), t=(y−1)/(y+1)≤1/3. Forty terms at fixed 2^56 scale lose <40 units by flooring; the omitted geometric tail is <1 unit. Adding 41 units is therefore an exact upper bound. All final comparisons use BigInt.

## 2. Only the constants change in the analytic proof

In the contour audit, the large-j determinant for all j≥36 and bounds .0008 M3^j/sqrt j<A_(j,1)<.0075 M3^j/sqrt j remain untouched. We restrict parameter j≥101 in the Chebyshev step. Substituting 1.02633 for 1.03883 gives
```
β≥−2·1.02633−ln(2·.003975)>2.7819,
α≤2·1.02633+ln(2·8102)<11.746,
11.746/2.7819<4.223,
ln(1.05)+3·11.746<52 ln2.
```
These comparisons have the same positive-log-series verification as the earlier audit. With a≥2^410 take j0=ceil(ln a/2.7819)≥101. Nonvanishing of the three consecutive determinants and the same cleared remainder gives
```
Λ=k ln2−a ln3 > 2^(−52) a^(−4.223)
```
for Λ>0 (Λ≥.1 trivial). This is independent of the preprint's finite prime-power tiling. At e=floor(log₂ x)≥300000, classical Rhin forces a≥2^410.

## 3. Rotation grid residual and high-minimum contradiction

For K=3.7, f=ln(37/30)/ln(3/2)<.5173 and the affine guard <.0001, so arc length <.5174. Set J=ceil(3691(e+4)/10000). Use the four rational phase grids 9/31,52/179,113/389,2651/9126 (errors <1/6000,1/70000,1/3500000,1/170000000), all certifiable from the previous positive log enclosures. Their visit caps are 17,94,202,4723. Include (q,c)=(1,1).

A finite block of n sites can be split into a first block of length q (or its truncated portion) and its remaining sites. The rotation phase for the remainder may be arbitrary, so the same bound holds: A(0)=0, A(n)=min_q[c_q+A(max(0,n−q))]. This definition is monotone since it equals the cheapest multiset of grid blocks whose total lengths reach n. The exact residual replay produces
```
max_(0≤r<9126) [A(r)−4723r/9126]
 = 26.435020819636204... <27   (at r=8816).
```
The inequality is a rational-integer comparison with denominator 9126. Hence A(J+1)≤(4723/9126)(J+1)+27≤.191022e+29. For e≥300000, log₂(12e)≤.0001e, and so log₂ U(e)≤.191122e+29, where U=24(J+1)2^A. (The total cycle length ≤3 times its macro number follows from exact physical log balance, not a restriction on individual macro length.)

The improved Padé lower bound and cycle identity would imply
```
e < 52+5.223 log₂ U(e)
  ≤ .998230206e + 203.467 < e
```
for e≥300000. Contradiction.

## 4. Independent finite-height endpoint bridge

For e<300000 replay the monotone interval certificate; for J<389 take the additional exact partial-q389 arc cap .5174+2J/3500000. All ten endpoint comparisons pass with 130000-bit enclosing logarithm intervals: 38153 common CF digits, final denominator 64988 bits, largest U 57338 bits. Some have zero whole-bit slack, making exact arithmetic important. The intervals are
```
(71,115),(116,228),(229,518),(519,1236),(1237,3092),
(3093,7950),(7951,20608),(20609,53778),(53779,140578),(140579,299999).
```
On each [a,b], monotonicity makes U(b)(q_j+q_(j+1))≤2^(a+1) sufficient. The large integers here are CF certificates, not direct trajectory searches. Below 2^71 use Barina's published convergence verification. The full independent replay:
```javascript
function logbounds(base,B){let p=BigInt(base),step=p*p,S=1n<<BigInt(B+1),lo=0n,t=S/p;for(let i=0;i<=B&&t;i++){lo+=t/BigInt(2*i+1);t/=step}return[lo,lo+BigInt(B+3)]}
let [l2,h2]=logbounds(3,130000),[l3,h3]=logbounds(2,130000);
const grids=[[1,1],[31,17],[179,94],[389,202],[9126,4723]],A=[0];for(let n=1;n<=111000;n++)A[n]=Math.min(...grids.map(([q,c])=>c+A[Math.max(0,n-q)]));
function U(e){let J=Math.floor((3691*(e+4)+9999)/10000),a=A[J+1];if(J<389){let q=389,p=113,sites=[];for(let j=0;j<=J;j++)sites.push((j*p)%q);sites.sort((a,b)=>a-b);let arr=[...sites,...sites.map(z=>z+q)],mx=0;for(let i=0;i<sites.length;i++){let j=i;while(j<i+sites.length&&BigInt(arr[j]-arr[i])*3500000n<=389n*(1810900n+2n*BigInt(J)))j++;mx=Math.max(mx,j-i)}a=Math.min(a,mx)}return 24n*BigInt(J+1)*(1n<<BigInt(a))}
let zones=[[71,115],[116,228],[229,518],[519,1236],[1237,3092],[3093,7950],[7951,20608],[20609,53778],[53779,140578],[140579,299999]],us=zones.map(([a,b])=>U(b));
let n1=l3,d1=h2,n2=h3,d2=l2,q0=1n,q1=0n,count=0,idx=0,result=[];
while(d1&&d2){let a=n1/d1,b=n2/d2;if(a!==b)break;let q=a*q1+q0;while(idx<us.length&&us[idx]<q&&count){let u=us[idx],lo=zones[idx][0],v=u*(q1+q);result.push({interval:zones[idx],ok:v<=1n<<BigInt(lo+1),bits:lo+1-v.toString(2).length,uBits:u.toString(2).length});idx++}[q0,q1]=[q1,q];[n1,d1]=[d1,n1%d1];[n2,d2]=[d2,n2%d2];count++}
console.log({count,lastbits:q1.toString(2).length,result});

```
The result moves the actual uniform bound beyond 3.69 and 3.695 without a new unverified analytic theorem. It says nothing yet about broader cycles or divergence. Crosswalk to the [general peak entropy model](https://github.com/eliottcassidy2000/math/commit/7d1231baeae0eba5ce0768209ce51e58ef5570c0): the mark-lift count is the real orbit expense, divided into literal named phase blocks; Chebyshev pays the independent denominator-clearing expense.
