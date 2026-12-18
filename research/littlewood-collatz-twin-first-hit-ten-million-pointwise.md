# The twin-reflection Collatz arm follows the symbolic first-hit wall through ten million moves

The [144/1440 pointwise certificate](./littlewood-collatz-144-1440-exact-first-hit-wall.md) gives exact agreement through 1,440 shortcuts; the [250,000-step extension](./collatz-twin-first-hit-250000-rational-fences-density.md) also gives explicit surviving residues. Here agreement holds for every integer start parameter s≥0 through **10,000,000** shortcuts. This is about the *even marked arm* with start A(s)=61118+531441s and comparison height m(s)=25339+196608s, not general Collatz convergence or a proof the arm always drops.

For s<5,010,000 a direct integer replay compares the true and symbolic tests through the first drop. They always agree. The latest drop is at step **311**, first attained at s=4,479,023. For s≥5,010,000 a single pair of rational log fences certifies all ten million depths. The symbolic survival residues at every finite depth still exist: the all-odd word survives, and it is attained modulo the corresponding power of two as A(s) has odd slope.

## No enormous powers in the uniform check

Put b_j=max(0,ceil((j+16)log_3 2)−11), k=b_j+11. The permitted symbol wall is o(j)≥b_j, where o(j) counts odd moves on the actual prefix. On an allowed prefix, T^j(A)≥A·3^o/2^j. The finite-start loss compared to the asymptotic ratio obeys
```
log[(531441/196608)/(A/m)]
 ≤ (531441·25339−196608·61118)/(196608·A).
```
Thus k log 3−(j+16)log 2 greater than or equal to this upper bound certifies T^j(A)≥m. At a first forbidden prefix without an earlier true drop, all pre-step values remain ≥m. The actual plus-one factor costs at most (b_j−1)/(3m) in the logarithmic inequality, so (j+16)log 2−(k−1)log 3 greater than this upper bound certifies the true strict drop. The forbidden case only applies for b_j≥1. Monotonicity of A and m makes it enough to check both bounds at s=5,010,000. This induction compares first hits, not merely endpoint drift.

Use directed rational enclosures of log 2 and log 3 from 100 positive terms of the atanh series, scaled by 10²⁶. Each floor discards less than one unit, and the remaining geometric tail is less than one unit. As j advances, add the bounds for log 2 and occasionally those for log 3: only small fixed-precision integer comparisons are needed. The comparison establishes both signed margins and the exact b_j. The small-start replay uses binary64 integers only while each next numerator is representable, and switches to BigInt before any possible loss of integer precision.

```js
const N=10_000_000, S=5_010_000,Q=10n**26n;
function logs(z) {
 z=BigInt(z);let a=z-1n,b=z+1n,u=a,v=b,L=0n;
 for(let i=0n;i<100n;i++){L+=2n*Q*u/((2n*i+1n)*v);u*=a*a;v*=b*b;}
 if(4n*Q*u>=v)throw Error("log tail");
 return [L,L+101n];
}
const [L2,U2]=logs(2),[L3,U3]=logs(3);
const D=531441n*25339n-196608n*61118n;
function fences(N,S) {
 const M=25339n+196608n*BigInt(S), A=61118n+531441n*BigInt(S);
 let jlo=16n*L2,jhi=16n*U2,klo=11n*L3,khi=11n*U3,b=0;
 for(let j=1;j<=N;j++){
  jlo+=L2;jhi+=U2;
  if(klo<=jhi){klo+=L3;khi+=U3;b++;}
  if(196608n*A*(klo-jhi)<D*Q)throw Error("allowed "+j);
  if(b && 3n*M*(jlo-khi+U3)<=BigInt(b-1)*Q)throw Error("forbidden "+j);
 }
}
function exceptions(S){
 const bt=[0];let jlo=16n*L2,jhi=16n*U2,klo=11n*L3,khi=11n*U3,b=0;
 for(let j=1;j<=4096;j++){
  jlo+=L2;jhi+=U2;
  if(klo<=jhi){klo+=L3;khi+=U3;b++;}
  if(klo<=jhi || (b && jlo<=khi-U3))throw Error("precision");
  bt.push(b);
 }
 const smallLimit=Math.floor((Number.MAX_SAFE_INTEGER-1)/3);
 let largest=0,site=-1,fallback=0;
 for(let s=0;s<S;s++){
  let x=61118+531441*s,m=25339+196608*s,k=0,j=1;
  for(;;j++){
   if(j===bt.length)throw Error("live "+s);
   if(x%2===0)x/=2;else if(x<=smallLimit){k++;x=(3*x+1)/2;}else break;
   if((x<m)!==(k<bt[j]))throw Error("separate "+s+" "+j);
   if(x<m)break;
  }
  if(x>=m){
   fallback++;let X=BigInt(x),M=BigInt(m);
   for(;;j++){
    if(j===bt.length)throw Error("big live");
    if(X%2n===0n)X/=2n;else {k++;X=(3n*X+1n)/2n;}
    if((X<M)!==(k<bt[j]))throw Error("big separate "+s+" "+j);
    if(X<M)break;
   }
  }
  if(j>largest){largest=j;site=s;}
 }
 return {largest,site,fallback};
}
fences(N,S);
const z=exceptions(S);
if(z.largest!==311||z.site!==4479023||z.fallback!==942)throw Error("record");
console.log(z);
```

Unlike the [symbolic oscillating asymptotic](./weil-collatz-144-1440-symbolic-first-hit-sharp-oscillating-asymptotic.md), this verifies a pointwise finite statement, even for a marked start of arbitrarily great height. It does not assert equality of the two walls after the certified horizon.
