# Paying the Prouhet wheel in dilation instead of drift

Cauchy's [six-class cutoff](https://github.com/eliottcassidy2000/math/blob/568c80c7a1b424faed2712ecf94b6061c2b8dced/research/cauchy-gilbreath-prouhet-collar-six-prime-classes.md) fixes dilation 3 and varies drift. Here we fix drift M and vary the common odd dilation D. This is the other axis of the [tensor projection bookkeeping](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deleted-tensor-cell-and-projected-curvature.md): keep the full decorated block support before projecting, then take its circular gap statistic separately in every prime class.

## Exact optimum at fixed drift

Let F contain (i,a) for both decorated blocks (0,2,2,4,3,4,2,2,0) and (0,2,3,2,4,4,2,2,0). The union half-offsets before dilation are M(9j+i)+a for 0<=j<m, plus 9mM and (9m+1)M+2. Use M>=3 for increasing offsets. Call an odd prime bad if this union fills every residue mod p. The least odd dilation is **exactly the product of all bad primes**. If p does not divide D, multiplication by 2D is a bijection on the wheel, so a full cover cannot be repaired. If p divides D every offset becomes zero and any nonzero starting class works. CRT combines the resulting avoidance conditions; primes >12m+2 cannot obstruct. The odd dilation keeps every binary trace after normalization but changes the physical magnitudes.

## Growth exponent of the exact optimum

Put q=9M, and for each unit k mod q let G_M(k) be the largest circular gap among the residues k(iM+a) mod q on the circumference q. For primes p not dividing q let k satisfy kp=-1 mod q. Multiplying the union by the inverse of q mod p yields length-m circular intervals with base points
```
((1+kp)/q)(iM+a) mod p .
```
Two bases (the first and second position) get one extra cell. After division by p, each base lies within O_M(1/p) of its limiting point k(iM+a)/q mod 1. The maximum circular gap changes by at most twice that point perturbation: shrink an open empty arc by the perturbation at each end, then argue in reverse. Subtracting one at the extra cells changes the maximum by at most one. Thus in this residue class p is bad up to the cutoff q m/G_M(k)+O_M(1), with only a bounded-width undecided band. The finitely many primes dividing q do not affect the exponent.

By the [prime number theorem in arithmetic progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf) for fixed q, partial summation gives the exact asymptotic
```
log D_min(m,M) = (E(M)+o(1))m,
E(M) = (q/phi(q)) sum_{k mod q, gcd(k,q)=1} 1/G_M(k).
```
The positive odd dilation is paid in physical scale: log(M D_min) has the same coefficient. This does not optimize over moving M, or certify consecutive primes.

For **M=5** there are 24 classes mod 45. The gap histogram is
```
G       6  7 10 11 13 14 20
count   2  2  8  6  2  2  2
```
It gives E(5)=4.42726023976024..., versus E(3)=4.95934065934066... (M=3 histogram 4:4, 5:6, 6:4, 7:2, 13:2). Fixing M=5 is an explicit upper construction on the unrestricted local physical-scale problem. At m=8 the exact least D is 40,533,275,055,273. The finite scan below finds M=5 uniquely best among fixed drifts 3 through 500; this scan is not a proof of a global optimum.

Any admissible pair (M,D), even with both varying, has MD divisible by each of Cauchy's forced primes p>=5: if p divides neither factor the same unscaled interval-cover obstruction applies. The unrestricted local minimum physical scale therefore lies between exp((3.1+o(1))m) and exp((4.427261+o(1))m). This makes a precise distinction between coarsening the binary triangle and realizing it in a bounded physical prime-gap regime.

## Replay

```js
const A=[0,2,2,4,3,4,2,2,0],B=[0,2,3,2,4,4,2,2,0];
const prime=n=>n>=2&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).some(d=>!(n%d));
function cost(m,M){
 let D=1n; const bad=[];
 for(let p=3;p<=12*m+2;p+=2)if(prime(p)){
  const S=new Set([9*m*M%p,((9*m+1)*M+2)%p]);
  for(let j=0;j<m&&S.size<p;j++)for(let i=0;i<9;i++){
   S.add(((9*j+i)*M+A[i])%p);S.add(((9*j+i)*M+B[i])%p);
  }
  if(S.size===p){D*=BigInt(p);bad.push(p)}
 }
 return [m,M,String(D),bad];
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function profile(M){
 const q=9*M, f={}; let E=0,N=0;
 for(let k=1;k<q;k++) if(gcd(k,q)===1){
   const S=[...new Set(A.flatMap((a,i)=>[(i*M+a)*k%q,(i*M+B[i])*k%q]))].sort((a,b)=>a-b);
   const g=Math.max(...S.map((x,i)=>(S[i+1]??S[0]+q)-x));
   f[g]=(f[g]??0)+1; E+=q/g; N++;
 }
 return [M,E/N,f];
}
console.log(profile(3),profile(5),[1,2,4,8,16].map(m=>cost(m,5)));
const ranks=Array.from({length:498},(_,i)=>profile(i+3)).sort((a,b)=>a[1]-b[1]);
if(ranks[0][0]!==5||!(ranks[1][1]>ranks[0][1]))throw Error("fixed drift best");
```
