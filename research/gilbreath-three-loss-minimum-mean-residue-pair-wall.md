# Minimum-mean pair cycles strengthen the odd three-loss endpoint wall

The [ternary repair alternation](https://github.com/eliottcassidy2000/math/blob/7964585134d2ff271ef5178595bf765e7b4b4351/research/gilbreath-ternary-charge-two-repairs-alternate.md) and the [105-wheel certificate](https://github.com/eliottcassidy2000/math/blob/e62f7ee4e17cd78ddd89875c70785cd41f97b4c1/research/gilbreath-three-loss-combined-105-wheel-single-residue.md) retain residue state across repairs. This note uses a small exact directed graph even on the difficult branch where H+2 misses a prime ≤23. The resulting unconditional endpoint floor for the **same hypothetical odd three-loss route**, over all H, is **129,231,906,275,887,813,071,554**. The actual upper prime endpoint must be larger. This is not a verification of Gilbreath below the endpoint.

Retain the established constants: the plateau provides L=345744867380 actual gaps 2(1+H·t_i), where t_i≥0, and every prime factor of H is at least q=345744867421. Pair adjacent gaps, M=L/2. For a wheel modulus W with gcd(H,W)=1, make a directed graph on units x mod W. A pair of costs a,b is a transition x→z exactly when the intermediate y=x+2+2Ha and terminal z=y+2+2Hb are both units. Weight x→z by the least a+b for such a pair. Searching 0≤a,b<W is complete after forbidding cost zero: a genuine pair cannot have two twin gaps above 3, and increasing a by W preserves the same states if the least representative was zero. Using only the lowest weight weakens the bound, never strengthens it. For the moduli here there is at least one intermediate for any two states because a,b can reach every class independently.

If the graph has N vertices and minimum cycle mean λ, every path of M pairs pays at least ceil(λ(M−N+1)): erase closed walks until a simple path of length at most N−1 remains, and its edge costs are nonnegative. Thus the real prime span is at least 2L+2H·ceil(λ(M−N+1)). No periodicity of the actual pair sequence is assumed. The certificate uses [Karp's minimum-cycle-mean formula](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1977/29121.html), with all starting vertices allowed and exact rational comparisons.

Take the first odd prime p≤23 not dividing H+2. For p=3 use W=3; otherwise 3|(H+2), and use W=3p. Minimizing λ over the allowed unit classes of H gives:
```
p             3    5    7   11    13     17     19     23
min mean      2   7/4  4/3  6/5  20/17  28/25  32/29  40/37
```
In these graphs N≤44. Use λ≥40/37 and H≥q to get the stated endpoint floor.

For the other branch, choose C=375000000000. If H>C the base two-gap charge alone gives a span above 129,654,325,268,191,489,734,760. If H≤C, H must be prime (C<q²). The branch with no missing prime ≤23 has H≡−2 mod 111546435. There are exactly 26 such primes in [q,C]. For each prime, take the best cycle bound at W=3p for p in {29,31,37,41,43} not dividing H+2. All 26 then have span at least 137,208,969,965,939,541,597,934. The first-missing-prime branch is therefore the limiting one in this certificate.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function cycle(W,H){
 const U=Array.from({length:W},(_,x)=>x).filter(x=>gcd(x,W)===1),n=U.length,I=new Map(U.map((x,i)=>[x,i])),E=U.map(()=>Array(n).fill(Infinity));
 for(let i=0;i<n;i++)for(let a=0;a<W;a++){
  const y=(U[i]+2+2*H*a)%W;if(!I.has(y))continue;
  for(let b=0;b<W;b++){
   const j=I.get((y+2+2*H*b)%W);if(j===undefined)continue;
   E[i][j]=Math.min(E[i][j],a+b||W);
  }
 }
 const D=[Array(n).fill(0)];
 for(let k=1;k<=n;k++){const v=Array(n).fill(Infinity);for(let i=0;i<n;i++)for(let j=0;j<n;j++)v[j]=Math.min(v[j],D[k-1][i]+E[i][j]);D.push(v);}
 let B=[Infinity,1];
 for(let j=0;j<n;j++){let A=[-Infinity,1];for(let k=0;k<n;k++){const c=D[n][j]-D[k][j],d=n-k;if(c*A[1]>A[0]*d)A=[c,d];}if(A[0]*B[1]<B[0]*A[1])B=A;}
 const g=gcd(B[0],B[1]);return [B[0]/g,B[1]/g];
}
const rows=[];
for(const p of [3,5,7,11,13,17,19,23]){
 const W=p===3?3:3*p;let min=[Infinity,1],hs=[];
 for(let h=1;h<W;h++){
  if(gcd(h,W)!==1||(h+2)%p===0||(p!==3&&h%3!==1))continue;
  const a=cycle(W,h),c=a[0]*min[1]-min[0]*a[1];
  if(c<0){min=a;hs=[]}if(c<=0)hs.push(h);
 }
 rows.push([p,min,hs]);
}

const q=345744867421n,L=345744867380n,M=L/2n,C=375000000000n,W=111546435n;
function prime(n){
 if(!(n%2n))return n===2n;
 for(let i=3n;i*i<=n;i+=2n)if(!(n%i))return false;
 return n>1n;
}
let sync=10n**30n,count=0;
for(let H=((q+2n+W-1n)/W)*W-2n;H<=C;H+=W)if(prime(H)){
 count++;let best=0n;
 for(const p of [29,31,37,41,43])if((H+2n)%BigInt(p)){
  const [u,v]=cycle(3*p,Number(H%BigInt(3*p)));
  const a=BigInt(u),b=BigInt(v);
  const x=(a*(M-BigInt(2*(p-1)-1))+b-1n)/b;
  if(x>best)best=x;
 }
 const span=2n*L+2n*H*best;
 if(span<sync)sync=span;
}
const miss=2n*L+2n*q*((40n*(M-43n)+36n)/37n);
const large=2n*L+2n*C*M;
if(rows.map(a=>a[1].join("/")).join()!=="2/1,7/4,4/3,6/5,20/17,28/25,32/29,40/37"||
 count!==26||sync!==137208969965939541597934n||
 miss!==129231906275887813071554n||large<=miss||sync<=miss)throw [rows,count,sync,miss,large];
console.log(rows,count,sync,miss,large);

```
