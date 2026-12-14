# The exact ordering clock for doubled Type II residues

This strengthens the [general ordering cutoff](https://github.com/eliottcassidy2000/math/blob/ff43946c3c6ccca49389ee0a20613b3e00b7987c/research/erdos_straus_pell_ray_ordering_cutoff_and_cubic_quintic_terms_20261214.md) by using the step of the prime residue progression itself. It uses [Jiang's primitive ratio](https://arxiv.org/html/2609.09204v1#S6) and the [complete inverse Pell ladder](https://github.com/eliottcassidy2000/math/blob/c5cd1f11f61976690ffe96e958d16a29a2f56cbd/research/erdos_straus_all_double_rows_pell_ladder_erdos_20261214.md). Fix m≥4. This concerns multiplicity, not existence, and does not prove Erdős–Straus.

## Exact prime-size clock
For a doubled divisor residue in row Y, write D=mY−1, θ=m²N, and use the inherited ladder
```
(s_0,z_0)=(1,1),    s_(j+1)=s_j+θz_j,    z_(j+1)=z_j+s_(j+1);
Y=m N s_j z_j,      u=g s_j²,             v=g θ z_j²,       g | N .
```
Thus v−u=gD. The first positive representative for p is p₀=D−mu; it is greater than Y because mu≤Y and m≥4. The full progression is p=p₀+tD, t≥0. **For prime p in this progression the smaller divisor always supplies an ordered Type II witness, and the larger does so exactly when t≥mg.** No blanket hypothesis such as p>mY² is necessary.

To see this, the primitive ratio belonging to a divisor w of Y² is a/c=w/Y in lowest terms, so tilded denominator b=(a+pc)/D is integral in the residue class. The Type II ordering Z≥Y is equivalent to b≥a, hence pY≥(D−1)w. The other conditions are automatic here: p>Y, a<p, and p∤D because otherwise the congruence D|(a+pc) would force p|a. The denominators are x=bY/c, pY and pZ=pbY/a; their integrality follows from ac|Y, and p∤x since p∤bY. With h=(p+mw)/D the inequality becomes simply hY≥2w.

For w=u, h=t+1 and 2u/Y≤2/m<1. For w=v, h=t+1+mg and 2v/Y=2mg z_j/s_j. This is 2mg at j=0. At j≥1 it is strictly between 2mg and 2mg+1, because 0<z_j/s_j−1=z_(j−1)/s_j<1/θ and g≤N. Thus the algebraic onset is t=mg−1 on the base tier and t=mg on higher tiers. The one earlier base position t=mg−1 is divisible by m, and is greater than m, so cannot be prime. This proves the uniform prime threshold.

## Improved count at a given prime
Put A=m(m+1) and L=floor((p+2m+1)/A). Any double row Y>L must be nonbase, with g=1 and t=m. Indeed the earliest permissible prime is (mg+1)D−mu. For g≥2 its excess over (m+1)D−m is m(g−1)D−mu+m>0 since mu≤Y<D. For g=1, the base row has onset (m+1)D−m exactly; on a higher row any t≥m+1 also exceeds that base threshold. Every possible above-L double therefore requires
```
p=(m+1)D−m s_j²,    j≥1,    (p+2m+1) divisible by m² N .
```
The divisibility uses Y divisible by mN and s_j≡1 mod θ. In particular no above-L double occurs unless **p≡−(2m+1) mod m²**, which is p≡7 mod 16 for m=4.

At each higher level j there is **at most one** above-L exception, and its parameter is the first N for which Y_j(N)>L. In fact the threshold equation and m s_j²≤Y_j(N)/N give p+m+1≥(A−1/N)Y_j(N). The monotonicity of the two ladder polynomials, whose coefficients are nonnegative, gives Y_j(N−1)≤(1−1/N)Y_j(N), taking Y_j(0)=0. Thus A Y_j(N−1)≤p+m+1≤p+2m+1, proving the claim. There are at most max(0,floor(log(K/m)/(4 log m))) such higher levels since Y_j(1)≥m^(4j+1). One can check just the first row above L on each level against the exact prime equation; let E_p(K) count those that succeed within K. For 1≤K<p, the previous universal count sharpens to
```
S_p(K) ≤ K + floor(min(K,L)/m) + E_p(K) .
```
Here E_p(K)=O_m(log K) and is zero outside the specified prime residue. For K=p−1 the surplus above K is at most p/[m²(m+1)]+O_m(log p). This is an upper bound only. The exceptional clause is real: for m=4, N=23, j=1, g=1, the verified prime p=250670551 doubles at Y=12560760, above L=12533528.

## Transient inventory on the higher ladders
As an integer inventory, not a prime count, higher level j and parameter N have m Σ_(g|N) g = m σ(N) positive progression positions before the second ordered witness starts. This is the ordering-weighted counterpart of the [ordinary divisor-count inventory](https://github.com/eliottcassidy2000/math/blob/0441de768d1717665716684e75fc2ac32dd9b/research/erdos242_all_double_type_ii_fibers_inverse_pell_20261214.md). For clarity the loss is counted separately for each (row,residue), and includes nonprime positions. With X_j=(K/m^(4j+1))^(1/(2j+1)), the total over j≥1 and Y≤K is
```
(m π²/12)(X_1²+X_2²) + O_m(K^(1/3) log(2K)).
```
Indeed for each fixed first or second level, Y_j(N) is a degree-2j+1 polynomial of leading coefficient m^(4j+1), so the cutoff is X_j+O_m(1). Summing σ via Σ_(a≤X) Σ_(b≤X/a)b gives π²X²/12+O(X log(2X)); changing X by O(1) costs O(X log(2X)). Higher levels use Y_j(N)≥m^(4j+1)N^(2j+1) and ∑_(N≤X)σ(N)=O(X²), and contribute O_m(K^(2/7)log(2K)). No distribution assertion about prime occupancy of these positions is made.

## Exact replay
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function prime(p){if(p<2n)return false;for(let d=2n;d*d<=p;d+=d===2n?1n:2n)if(p%d===0n)return false;return true;}
function reps(m,p,Y,u){
 const D=m*Y-1n,d=gcd(u,Y),a=u/d,c=Y/d;
 if((a+p*c)%D!==0n)return false;
 const b=(a+p*c)/D,x=b*Y/c,Z=b*Y/a;
 if(x%p===0n||Z<Y)return false;
 if(m*x*Y*Z!==p*Y*Z+x*Y+x*Z)throw Error("rational identity");
 return true;
}
function must(x){if(!x)throw Error("certificate");}
let analytic=0,actual=0;
for(let m=4n;m<=9n;m++)for(let N=1n;N<=24n;N++){
 const theta=m*m*N;let s=1n,v=1n;
 for(let j=0;j<4;j++){
  const Y=m*N*s*v,D=m*Y-1n;
  for(let g=1n;g<=N;g++)if(N%g===0n){
   const u=g*s*s,w=g*theta*v*v,p0=D-m*u;
   must(p0>Y&&w-u===g*D);
   const k=m*g-1n+BigInt(j>0);
   for(const t of new Set([0n,k-1n,k,k+1n,m*g,m*g+1n]))if(t>=0){
    const p=p0+t*D;
    // The two ordering comparisons are independent of primality.
    must(p*Y>=(D-1n)*u);
    must((p*Y>=(D-1n)*w)===(t>=k));analytic++;
    if(p<=2000000n&&prime(p)){
     must(reps(m,p,Y,u));
     must(reps(m,p,Y,w)===(t>=m*g));actual++;
     if(reps(m,p,Y,w)&&p<m*(m+1n)*Y-(2n*m+1n)){
      must(j>0&&g===1n&&t===m&&(p+2n*m+1n)%(m*m*N)===0n);
     }
    }
   }
  }
  s+=theta*v;v+=s;
 }
}
const m=4n,N=23n,s=369n,v=370n,Y=m*N*s*v,D=m*Y-1n,p=250670551n;
must(Y===12560760n&&D===50243039n&&prime(p));
must(p===(m+1n)*D-m*s*s&&reps(m,p,Y,s*s)&&reps(m,p,Y,m*m*N*v*v));
must(Y>(p+2n*m+1n)/(m*(m+1n)));
console.log({analytic,actual,example:{p:String(p),Y:String(Y),cut:String((p+2n*m+1n)/(m*(m+1n)))}});

```
