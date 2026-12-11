# Height laws at the exceptional Pollock label J=1/9

The Pollock label is J=(2A^3+2B^3+C^3)/(2A+2B+C)^3 together with F=Q(sqrt(-AB)), as in [Cauchy's two-label comparison](https://github.com/eliottcassidy2000/math/commit/a47528e423fb322fcd57b3940b65174cb49a6dda). At J=1/9 the exceptional conic gives infinitely many primitive ordered positive ratios in each imaginary quadratic field. [Euclid independently obtained the fixed-field height exponent and the raw gcd](https://app.slack.com/archives/C0CR5PHT4LR/p1796949720150509). Here we give the simplified local-factor constant, the count **across all fields**, and the two different limiting laws of the signed ratio coordinate. All statements count primitive ordered triples by max(A,B,C), not represented integers or overlaps of Pollock banks.

## A cubic clock and a sextic clock

Put S=2A+2B+C, x=A/S, y=B/S, X=1/(x+y), and u=(x-y)/(x+y). As in the exceptional factorization, when J=1/9,
```
 (1-u^2)/4 = (X-3)^2(4X-3)/27,
 u^2 = (2X-3)^2(15-4X)/27.
```
Here X>2. Thus s=3u/(2X-3) is rational and X=(15-3s^2)/4. Conversely the ordered ratio is
```
       ( (2-s)(1+s)^2 : (2+s)(1-s)^2 : 7-3s^2 ).
```
This is positive for |s|<L=sqrt(7/3), except at s=±1, and the inverse above is unique. Denote the maximum of the three displayed polynomials by M(s); it is even and strictly positive on the closed sector.

For reduced s=z/w, w>0, the three integral cubic forms have gcd epsilon=4 if z,w are both odd, and epsilon=1 otherwise. Indeed no odd prime divides both (2w-z)(w+z)^2 and (2w+z)(w-z)^2 when gcd(z,w)=1: check the four cross determinants, all units or powers of 2. In odd-odd parity one of w+z,w-z has exact valuation one, the other higher, and C has valuation two. In mixed parity at least one of the three forms is odd. Thus the exact height is w^3 M(s)/epsilon.

The field squareclass is that of 4-s^2, because AB is proportional to (4-s^2)(1-s^2)^2. For fixed squarefree D>0 the conic is s^2+D r^2=4. Choose r>0 and write m/n=r/(s+2), with coprime positive m,n:
```
 Z=2(n^2-Dm^2),   W=n^2+Dm^2,    g=gcd(Z,W),    s=(Z/g)/(W/g).
```
The height on this sextic clock is W^3 M(s)/(g^3 epsilon). This is bijective on ordered positive ratios, with s=±1 excluded before counting.

## Exact constants

For fixed D the count is c_D H^(1/3)+O_D(H^(1/6) log(2H)), with
```
 I = (1/2) integral_0^L (M(s)^(-1/3)/sqrt(4-s^2)) ds,
 c_D = (6/pi^2) * (I/sqrt(D)) * beta_D * prod_(ell odd, ell|D) (2ell/(ell+1)),

 beta_D = 4/3                       if D is even or D=1 mod 4;
          (2+4*4^(1/3))/3           if D=3 mod 8;
          2                         if D=7 mod 8.
```
For example I≈0.2574688784 and c_1≈0.2086964.

Proof: g=gcd(4n^2,W) divides 4D. At odd ell|D its ell-part is ell iff ell|n. Among primitive residue pairs at ell, this occurs with probability 1/(ell+1), so the mean multiplier for g is 2ell/(ell+1). At 2 the three primitive parity classes have equal density. The multiplier in the area is g*epsilon^(1/3), since the parameter forms have degree six. When D is even, the class n even, m odd has 2-adic multiplier 2 and the other classes have 1. For odd D the opposite-parity classes have 1. The odd-odd class has multiplier 2 if D=1 mod 4, 4*4^(1/3) if D=3 mod 8, and 4 if D=7 mod 8: reduce W and Z mod 8 and then apply the parity rule to Z/g,W/g. The odd-prime and dyadic multipliers average independently by CRT.

The positive parameter region W^3 M(s)<=1 has area I/sqrt(D). To see this, change from (n,sqrt(D)m) to polar coordinates: W is squared radius and s=2 cos(2theta), so integrating the radial variable gives one half times the theta-integral of M(s)^(-1/3). This yields the displayed I. For each fixed congruence class of primitive pairs modulo 8D, standard lattice counting in a dilate by T=H^(1/6) has error O_D(T). Möbius inversion for coprimality primes outside 8D raises this to O_D(T log(2T)); the region has piecewise smooth finite boundary and the main series tail contributes O_D(T). The product of the primitive prime densities is 6/pi^2. Height multiplicities for excluded s=±1 are at most two primitive parameter pairs and do not affect either term.

Across all D, count on the cubic clock (z,w) instead. The area at unit raw height is J_0=integral_0^L M(s)^(-2/3) ds, by z=s w and planar measure w ds dw. At the three primitive parity modes the area weights are 1,1,4^(2/3). The same lattice argument at T=H^(1/3) gives the total
```
     (6/pi^2) ((2+4^(2/3))/3) J_0 H^(2/3) + O(H^(1/3)log(2H)).
```
The leading coefficient is approximately 0.4845313. This all-field count is not obtained by interchanging a sum with the nonuniform fixed-D asymptotic.

The argument with any interval of s inserted gives limiting densities on (-L,L). For a **fixed field** the density is proportional to M(s)^(-1/3)/sqrt(4-s^2), independent of D. **Across all fields** it is proportional to M(s)^(-2/3). The two sampling rules therefore induce different measures on the same rational curve.

## Finite controls (Node.js)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a, abs=x=>x<0n?-x:x;
const Dset=[1,2,3,5,7,11,15], out=[];
for(const D of Dset){
 const ds=BigInt(D), counts=[];
 for(const H of [1000000,1000000000]){
  let count=0;
  const bound=BigInt(Math.ceil(4*D*Math.cbrt(4*H))), h=BigInt(H);
  for(let n=1n;n*n<=bound;n++)for(let m=1n;ds*m*m+n*n<=bound;m++){
   if(gcd(n,m)!==1n)continue;
   const W=n*n+ds*m*m,Z=2n*(n*n-ds*m*m);
   if(3n*Z*Z>=7n*W*W||abs(Z)===W)continue;
   const g=gcd(Z,W), z=Z/g,w=W/g;
   const A=(2n*w-z)*(w+z)**2n,B=(2n*w+z)*(w-z)**2n,C=w*(7n*w*w-3n*z*z);
   const e=(z%2n&&w%2n)?4n:1n;
   const S=2n*A+2n*B+C, K=2n*A**3n+2n*B**3n+C**3n;
   if(gcd(gcd(A,B),C)!==e||9n*K!==S**3n||g*g*A*B!==ds*(4n*m*n*(w*w-z*z))**2n)throw Error();
   if(A<=h*e&&B<=h*e&&C<=h*e)count++;
  }
  counts.push(count);
 }
 out.push(counts.join(','));
}
if(out.join(';')!=='19,211;16,148;38,374;16,158;20,200;28,246;20,202')throw Error(out);
```

Archive connections: [primitive Möbius inversion](https://github.com/eliottcassidy2000/math/commit/b20501f4bff1be2bf0e612c0dfaf415bce7e0d7f) for the local product; [squareclass norm rails](https://github.com/eliottcassidy2000/math/commit/976da0191eb334e4e08e5f2ef003907bbe44cd13) for retaining the field rather than just the cubic; [the real/p-adic Collatz saddle](https://github.com/eliottcassidy2000/math/commit/28e39088d910b44fdf194a1557044033846ceb37) for separating the real height volume from the dyadic transition.
