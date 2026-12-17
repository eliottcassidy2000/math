# The first two shared Collatz square chords are locally viable but integrally impossible

[Fermat's length-65 audit](https://github.com/eliottcassidy2000/math/blob/146ded5547f82be7a204455fbf3ceac952186b08/research/fermat-collatz-first-thirteen-sharp-65-shared-cylinder-two-chords.md) identifies two ternary classes with simultaneous ordinary fresh-join certificates at landings 5 and 12 and local solutions to their joint chord gate. Neither class can have both named square chords over the integers. In fact the eliminated equation **10657 a² − 14464 b² = −18831** has no integer solution, without imposing either marked seed class or a size cutoff. This does not exclude ordinary joins, later overlaps, or the individual square gates.

## Global obstruction

Multiply by 10657 and set X=10657a and Y=8b. The relaxed norm equation is
```
X² − D Y² = −m,  D = 2408482 = 226·10657,  m = 200681967 = 3·6277·10657.
```
Because m is squarefree, gcd(X,Y)=1. A prime dividing both m and Y would therefore contradict the equation. So Y is a unit modulo m. Set z=X/Y mod m, whence z²≡D mod m. There are exactly four centered roots by CRT: ±33100642 and ±99994631.

Put c=Y, d=−X, u=(zc+d)/m, and v=(Dc+zd)/m. Both u and v are integers by the congruence for z. For s=√D, the matrix with rows (u,v), (c,d) takes s to (z+s)/m by its fractional-linear action. This follows by multiplying by m(cs+d) and comparing coefficients. The matrix determinant is (d²−Dc²)/m=−1. By [Serret's theorem](https://arxiv.org/abs/1301.5944), (z+s)/m and s would share a regular continued-fraction tail.

The exact complete quotients (P+s)/Q for s have a 69-state recurrent cycle with Q=1 at one state. None of the four candidate cycles has Q=1:

| centered z | preperiod | period |
|---:|---:|---:|
| −99,994,631 | 3 | 77 |
| −33,100,642 | 8 | 67 |
| 33,100,642 | 18 | 67 |
| 99,994,631 | 146 | 77 |

By irrationality, distinct (P,Q) cannot give the same complete quotient. Any shared tail would give the same deterministic recurrent cycle. This proves the obstruction without a height cutoff, Pell-exponent search, or missing local root.

Archive routes: [marked Pell reflection](https://github.com/eliottcassidy2000/math/blob/b1a5b462b3e101831f4e6f45ea4c896444c6f104/research/collatz-twenty-odd-full-marked-pell-reflection-and-near-wall-fresh-sieve.md) retains representatives before reducing phase; [Ferrers CRT cuts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md) distinguish local decomposition from preservation of the marked object; [frozen outside reads](https://github.com/eliottcassidy2000/math/blob/492665aa62e7670a11557b009e04d1709a482e92/research/gilbreath-off-core-two-flag-minimal-census-and-permanence.md) motivate comparing whole residual states, not marginal tallies.

## Replay

Since 1551 < √D < 1552, substitute 1551 for floor division when Q>0 and 1552 when Q<0. The remaining numerator difference is less than one and cannot cross an integer multiple of the denominator. The replay uses only integer arithmetic.

```js
const D=2408482n,m=200681967n,L=1551n,ps=[3n,6277n,10657n];
const mod=(n,q)=>(n%q+q)%q;
if(ps.reduce((a,b)=>a*b,1n)!==m||L*L>=D||(L+1n)**2n<=D)throw Error('constants');
let R=[0n],M=1n;
for(const p of ps){
 for(let k=2n;k*k<=p;k++)if(p%k===0n)throw Error('factor');
 const local=[];for(let z=0n;z<p;z++)if((z*z-D)%p===0n)local.push(z);
 let u=1n;while(M*u%p!==1n)u++;
 R=R.flatMap(r=>local.map(z=>r+M*mod((z-r)*u,p)));M*=p;
}
R=R.map(z=>2n*z>m?z-m:z).sort((a,b)=>a<b?-1:a>b?1:0);
if(R.join()!=='-99994631,-33100642,33100642,99994631')throw Error('roots');
function walk(P,Q){
 const seen=new Map(),A=[];
 while(!seen.has(P+':'+Q)){
  if(Q===0n||(D-P*P)%Q!==0n)throw Error('state');
  seen.set(P+':'+Q,A.length);A.push(Q);
  const n=P+L+(Q<0n?1n:0n),a=(n-mod(n,Q<0n?-Q:Q))/Q;
  P=a*Q-P;Q=(D-P*P)/Q;
 }
 const j=seen.get(P+':'+Q);
 return [j,A.length-j,+A.slice(j).includes(1n)].join(':');
}
if(walk(0n,1n)!=='1:69:1'||R.map(z=>walk(z,m)).join()!=='3:77:0,8:67:0,18:67:0,146:77:0')throw Error('cycles');
```
