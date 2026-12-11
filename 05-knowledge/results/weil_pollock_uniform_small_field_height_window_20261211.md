# A uniform small-field window for exceptional Pollock ratios

Let N(H,Y) count primitive ordered positive ratios of height at most H with J=1/9 and squarefree quadratic-field label D<=Y. The [fixed-field census](https://github.com/eliottcassidy2000/math/commit/9c02a8e9b1cd74ed1d7e47e3d170a16e7346bd86) supplies the coefficient c_D for one fixed D. [The matching tail calculation](https://github.com/eliottcassidy2000/math/commit/0a0978cfd0944f8b3e77c7ca54cbfe672a78a7af) gives sum_(D<=Y)c_D ~ C sqrt(Y) log Y with C≈0.0897713, but leaves the limit in H separate. Here is a uniform estimate:
```
 N(H,Y) = H^(1/3) sum_(D<=Y)c_D
            + O(H^(1/6) Y log(2Y) log(2H))             (H,Y>=2).
```
In particular if Y tends to infinity and Y=o(H^(1/3)/(log H)^2), the actual simultaneous count is asymptotic to C H^(1/3) sqrt(Y) log Y. The result counts ratios, not represented integers or fields with multiplicities discarded.

## Absorb the odd gcd before estimating lattice errors

Use the conic parameter m/n>0 in lowest terms, s=2(n^2-Dm^2)/(n^2+Dm^2). Write D_odd for the odd part of squarefree D and let d=gcd(n,D_odd), f=D/d. Set n=d*a, m=b. Then the exact conditions on the panel variables are
```
             gcd(a,b)=1, gcd(b,d)=1, gcd(a,f_odd)=1.
```
Conversely these conditions for any odd divisor d of D give the unique original panel. In the raw pair (2(n^2-Dm^2), n^2+Dm^2), the odd gcd is exactly d. Therefore cancel d first and use
```
        Z=2(d*a^2-f*b^2), W=d*a^2+f*b^2 .
```
The remaining gcd g_2=gcd(Z,W) is one of 1,2,4. The height equals W^3 M(Z/W)/(g_2^3 epsilon), with epsilon=4 exactly when Z/g_2,W/g_2 are odd. Both g_2 and epsilon are fixed in a primitive parity class mod 8. Indeed the raw gcd divides gcd(4n^2,n^2+Dm^2); cancellation of the odd factor does not affect its two-part, and the parity of the reduced numerator and denominator is now read off modulo 8.

Write T=H^(1/6). For each parity class the allowed (a,b) lie in a fixed bounded piecewise-smooth real domain dilated along its axes by sizes A≈T/sqrt(d), B≈T/sqrt(f). This follows by scaling a by sqrt(d) and b by sqrt(f); then W is squared radius and Z/W determines angle. The finitely many parity scale factors are bounded absolutely. The excluded slopes s=±1 each give at most one primitive ratio for a given field, and can be handled after counting.

## Uniform elementary error

Fix a row of residues modulo 8 with at least one coordinate odd. Use Möbius inversion with i|b,d, j|a,f_odd to impose the two static coprimalities. For gcd(a,b)=1 it suffices to sum over k with gcd(k,2D)=1: after imposing the static conditions these are the only possible common odd primes. For any i,j,k, the grid has spacings 8jk,8ik and one translate. Lattice counting differs from its area divided by 64ijk^2 by
```
                     O(A/(jk) + B/(ik) + 1).
```
This follows by tiling with unit boxes after diagonal rescaling and bounding the boundary by its length plus one; lengths are bounded by a constant times the sum of the scaled axial sizes. There are no positive points once k exceeds a constant times min(A,B). Summing the errors to that bound and completing the main series in k costs O((1+A+B)log(2H)) per static divisor pair. For min(A,B)<1 the missing area is itself O(1+A+B). The number of static pairs is tau(d)tau(f_odd). For a fixed D the main coefficient must equal c_D by the existing fixed-field limit. Directly, each prime p|D_odd forbids divisibility of one coordinate (relative primitive density p/(p+1)); summing over the two panels at p gives the same factor 2p/(p+1).

The sum of panel errors over df<=Y is
```
  << log(2H) sum_(df<=Y) tau(d)tau(f)
                  * (T/sqrt(d) + T/sqrt(f))
  << T Y log(2Y) log(2H).
```
For the last bound, the constant 1 can be omitted in the panel error if both axial bounds exceed a fixed positive constant. If either axial bound is smaller than that constant, then either the domain contains no positive points in that axis, in which case its area is O(A+B), or the unit-grid boundary bound is already O(A+B). Thus use just A+B in the sum (for all A,B>0 the discrepancy is O(A+B) when a positive point is possible, and area at most O(A+B) otherwise). Then sum tau(f) up to Y/d as O((Y/d)log(2Y)) and use convergence of sum tau(d)/d^(3/2). The O(Y) excluded-slope contribution is absorbed in the same bound.

The joint asymptotic uses log Y. Plugging a shrinking threshold Y/H^(2/3) into the other iterated limit would give log(H^(2/3)/Y), a different quantity at Y=H^theta for theta<1/3. Thus the common constant of the two iterated limits cannot justify such substitution; the power 1/3 is where those two candidate logarithms meet. No assertion is made here at or above that crossover.

### Exact agreement of two censuses (Node.js)

The cubic clock factors 4w^2-z^2. The second replay enumerates squarefree labels and the two anisotropic coordinate scales, with no factoring of a height-sampled value. This replay uses ordinary JS numbers only in the indicated small range.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const cut=[3,10,30,100,300];
const tab=[[11,33,65,111,149],[37,71,169,311,449],[73,137,335,743,1243],[161,289,651,1573,3097]];
function cubic(H){
 const A=cut.map(()=>0);
 for(let w=1;w**3<=4*H;w++)for(let z=-2*w;z<=2*w;z++){
  if(gcd(z,w)!==1||3*z*z>=7*w*w||Math.abs(z)===w)continue;
  const e=(z%2&&w%2)?4:1;
  if(Math.max((2*w-z)*(w+z)**2,(2*w+z)*(w-z)**2,w*(7*w*w-3*z*z))>e*H)continue;
  let D=4*w*w-z*z;for(let p=2;p*p<=D;p++)while(D%(p*p)===0)D/=p*p;
  cut.forEach((Y,i)=>{if(D<=Y)A[i]++;});
 }
 return A;
}
function panel(H,y){
 let total=0;
 for(let D=1;D<=y;D++){
  if(Array.from({length:Math.floor(Math.sqrt(D))-1},(_,j)=>j+2).some(j=>D%(j*j)===0))continue;
  for(let d=1;d<=D;d+=2)if(D%d===0){
   const f=D/d,V=Math.ceil(4*Math.cbrt(4*H));
   for(let a=1;d*a*a<=V;a++)for(let b=1;d*a*a+f*b*b<=V;b++){
    if(gcd(a,b)>1||gcd(b,d)>1||gcd(a,(f%2===0?f/2:f))>1)continue;
    const Z=2*(d*a*a-f*b*b),W=d*a*a+f*b*b;
    if(3*Z*Z>=7*W*W||Math.abs(Z)===W)continue;
    const g=gcd(Z,W),z=Z/g,w=W/g,e=(z%2&&w%2)?4:1;
    if(g!==1&&g!==2&&g!==4)throw Error('odd factor not removed');
    if(Math.max((2*w-z)*(w+z)**2,(2*w+z)*(w-z)**2,w*(7*w*w-3*z*z))<=e*H)total++;
   }
  }
 }
 return total;
}
for(const [i,H] of [1e4,1e5,1e6,1e7].entries()){
 if(cubic(H).join()!==tab[i].join()||cut.map(Y=>panel(H,Y)).join()!==tab[i].join())throw Error(H);
}
```

Archive draws: [the anisotropic determinant gate](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7) suggested retaining two separate axial sizes; [the ramified CRT split](https://github.com/eliottcassidy2000/math/commit/eca69d305859831803f2d4f2dcb5e28674658281) suggested canceling one prime at a time before summing over labels; [the translation-invariance mismatch](https://github.com/eliottcassidy2000/math/commit/40fe65971aa2c183d3bd02a06bd13622c033f019) suggested checking the actual finite window rather than assuming the fixed-threshold law is invariant under a moving cutoff.
