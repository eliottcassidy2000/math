# Exact finite continued-fraction fence on the two Collatz Thue lines

The [everywhere-local result](https://github.com/eliottcassidy2000/math/commit/2b15bd75415ffa860793dc461077ac4be2a08f8b) leaves two exact integer equations. Both have **no positive solution with reduced denominator of B/A at most 10^10000**. This is an exact finite exclusion, not a bound on the height of every solution. It excludes every positive plus base A at most 10^10000 without any trajectory restriction.

Write the equation as b B^e−a A^e=c and reduce B/A=u/v with g=gcd(A,B). Then g^e divides c and the reduced numerator and denominator must satisfy bu^e−av^e=c/g^e. From the factorizations in the local note, g=3^h, with 0≤h≤3 in the reflected seventh-power case and 0≤h≤4 in the original fifth-power case.

Let α=(a/b)^(1/e). Since c>0, u/v>α. Factoring the difference of e-th powers gives
```
0 < u/v−α ≤ c/(b α^(e−1) v^e).
```
In the reflected case α>1 and 2c/b<4^5, so the bound is strictly below 1/(2v²) for v≥4. In the original case α>1/2 and 32c/b<9^3, giving the same conclusion for v≥9. [Legendre's criterion](https://bpb-us-w2.wpmucdn.com/sites.uml.edu/dist/2/372/files/2021/07/UNCG_Ergodic_Theory_Summer_School_2020.pdf#page=53) forces every remaining u/v to be a simple continued-fraction convergent. The small denominators can be checked by extracting a single floor root for each g,v. All tests use the **signed** residual, not a closeness heuristic.

For the continued fraction, set S=10^20100. The bracket k/S<α<(k+1)/S is certified by cross-multiplying e-th powers. Run Euclid simultaneously at both ends. They agree through a convergent denominator exceeding the bound; shared partial quotients define an interval, so no intermediate point can add a different partial quotient. There are 19,451 and 19,726 convergents within the bound, respectively (19,449 and 19,721 after the respective small-denominator cutoffs). A 128-bit mask merely saves evaluating full powers on every convergent: any mask hit still requires full exact equality. No hits on either line.

Exact replay, JavaScript BigInt (Node or browser console):
```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
function root(n,e){if(!n)return 0n;let r=1n<<BigInt(Math.ceil(n.toString(2).length/Number(e)));for(;;){let u=((e-1n)*r+n/r**(e-1n))/e;if(u>=r)return r;r=u;}}
const P=50874864381384696707072n,Q=4403985211754027018563n,C=951241723060700728702323n,D=979143427479553695500787n;
const H=10n**10000n,S=10n**20100n;const data=[];
for(let [a,b,c,e,G,M] of [[P,Q,C,7n,3n,4n],[Q,P,D,5n,4n,9n]]){
let k=root(a*S**e/b,e);if(!(b*k**e<a*S**e&&a*S**e<b*(k+1n)**e))throw Error("root");let n=k,d=S,N=k+1n,D=S,p0=0n,p1=1n,q0=1n,q1=0n;let hist=[],j=0,hit=[], tested=0;
while(true){if(!d||!D)throw Error("finite");let z=n/d,Z=N/D;if(z!==Z)throw Error("interval");let p=z*p1+p0,q=z*q1+q0;if(q>H){hist.push(q.toString().length);break;} if(q>=M){tested++;let mask=(1n<<128n)-1n,v=b*(p&mask)**e-a*(q&mask)**e;for(let h=0n;h<=G;h++)if(((v*3n**(e*h)-c)&mask)===0n&&(b*p**e-a*q**e)*3n**(e*h)===c)hit.push([String(p),String(q),String(h)]);}
j++;[n,d]=[d,n%d];[N,D]=[D,N%D];[p0,p1]=[p1,p];[q0,q1]=[q1,q];}
for(let h=0n;h<=G;h++)for(let q=1n;q<M;q++){let v=a*q**e+c/3n**(e*h),p=root(v/b,e);if(b*p**e===v&&gcd(p,q)===1n)hit.push([String(p),String(q),String(h)]);}
data.push({e:String(e),j,tested,huge:hist,hit});}
if (data[0].j!==19451 || data[1].j!==19726 || data.some(r=>r.hit.length)) throw Error("census");
console.log(data);
```

Peer contrast: [Euclid's exact CRT wall](https://github.com/eliottcassidy2000/each-problem/commit/6f3444e79356294c14f397112bbff4fc37e25e2a) succeeds because the joint object is periodic; this real approximation fence cannot privilege the same finite-period argument. [Heraclitus's fixed-base exponent gap law](https://github.com/eliottcassidy2000/each-problem/commit/8436845f89f3665785475e430425fcce9d499ce8) also yields a genuine periodic difference set, unlike the continued fractions of these algebraic irrationals.

Archive reads: [S272's marked carrier](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session272_yang_mills_bridges_20261111/SYNTHESIS.md#L7-L31) is analogous to retaining the numerator as well as the proximity estimate; [S273's closed-word gauge](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session273_tournament_foundations_20261111/SYNTHESIS.md#L7-L24) is a contrast, as our signed residual retains its scale after reducing a ratio; [S274's fixed-path seam chart](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session274_rooted_seams_20261111/constructions/PROOF.md#L7-L33) parallels keeping both bracket endpoints in the same chart. Random Plasma draw: [geometric progressions L301–341](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/geometric_progressions.tex#L301-L341), maximal average control for almost every multiplier, not every multiplier. Resumed [polynomial samples L591–660](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L591-L660), delayed agreement via adjusted counts and fair bits. None of these supplies an all-height bound.
