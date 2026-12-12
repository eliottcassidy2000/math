# The norm-three threshold survives unrestricted quadratic numerators

[Weil's 5-flip grid](https://github.com/eliottcassidy2000/math/commit/35f263d7f94c6185750ea71f6c5e7b2bc94ac056) excludes all-prime norms one and two when the first numerator is rational. Here the exclusion is extended to the *whole* polarized lattice, including nonrational first numerators, by classifying the first two spherical shells. The norm-three marks in the 5-flip and 17-flip infinite families are consequently global lattice minima for their marked slope, not just minima in a fiber or among rational first numerators.

Use the same odd squarefree discriminant D with all prime divisors 1 mod 4, and fix a slope s²≡−1 mod D in the positive rank-four comparison. Let U (odd), V (even) be the absolute legs of the Gaussian norm-D generator for this slope, as in the [sharp fixed-frame height](https://github.com/eliottcassidy2000/math/commit/4bca0b5060379bb62cea96d78e8b1105870a5efa). We count vectors, not sign pairs.

- **Squared trace norm 1:** exactly eight all-prime generators if V=2, and none otherwise.
- **Squared trace norm 2:** exactly two rational-numerator all-prime generators if V=2 or if U=1 and 4|V; none otherwise. The only nonrational numerator exception is D=5, which adds sixteen more at each of its two slopes.

In particular any slope not on that list has least all-prime squared norm at least three. It has some all-prime generator: set the first numerator to 1 and choose the second (v+√D)/2 with v odd and v≡2s mod D. The fixed trace-one coefficient makes it a unit at inert primes.

## Proof by the integral numerator shape

Write the numerators as a=(u+k√D)/2 and b=(v+l√D)/2, with u≡k and v≡l mod 2 and v≡su mod D. The squared trace norm of (a/√D,b/√D) is
```
H = (u²+v²+D(k²+l²))/(2D).
```
Generation at the ramified primes forces u and v to be units modulo D. At split unramified primes test the first numerator's field norm, at inert primes the second (a unit in a finite field or in the two split factors is equivalent to having nonzero norm).

For norm one the only shape has exactly one of k,l equal to ±1 and the other zero, with u²+v²=D. The rational/rational case would give integers with positive square sum D/2, impossible, and both nonzero would force u=v=0. The shape is the eight unit vectors already constructed. The field norms of its two numerators have absolute value (V/2)², so any prime dividing V/2 fails on whichever sheet is required; if V=2 every test passes.

For norm two let d=k²+l². Here d<4, since ramified units exclude u=v=0. Modulo 4 one has u²+v²≡d but also u²+v²=(4−d)D, hence d is even. There are only two cases:

* d=0: the two integer numerators are signed Gaussian legs. An odd prime divisor of either leg splits, since the other leg is coprime and its square equals D modulo that prime. Thus the first leg is either ±1 or a power of 2. If it is odd, the other leg has to be divisible by 4 (otherwise 2 is inert and reads that even leg). If it is even, it must be exactly ±2, since a higher power of 2 makes D≡1 mod 8 and the split prime 2 reads the first sheet. In each permitted placement of legs the slope determines the relative sign, leaving two vectors.
* d=2: both k,l are ±1 and u²+v²=2D. The numerator norms (u²−D)/4 and (v²−D)/4 are opposites. Any prime divisor of this common absolute norm forces failure no matter which sheet it reads; a ramified divisor also fails. Thus its absolute value must be one, giving odd squares u²=D±4 and v²=D∓4. Two positive odd squares differ by eight only at 1 and 9, so D=5. Either leg placement is allowed, the slope leaves two consistent numerator signings, and the two √D coefficients independently have two signs, giving sixteen.

## Two applications: no hidden norm-one or norm-two generator

For Weil's c=650j+2, D=c²+1, and the changed slope s=c+D/5, the corresponding Gaussian legs are
```
u=(3−4c)/5,    v=(4+3c)/5 .
```
The sum of their squares is D; also v−su=(4−u)D/5 is a multiple of D. For j≥1 both leg magnitudes exceed two. Therefore the [infinitely many rational-first norm-three examples](https://app.slack.com/archives/C0CR5PHT4LR/p1797042985077519) have minimum exactly three even when both numerator coordinates range over the full quadratic order.

For the [17-flip family](https://github.com/eliottcassidy2000/math/commit/15e94599c727d72fd7bc9695dc17fdfbdf83597c), put c=34a−38 and s=c+kD/17 with k≡−(2a)^(-1) mod 17. Its Gaussian legs in the changed slope are
```
u=(15+8c)/17=16a−17,    v=(15c−8)/17=30a−34.
```
Again u²+v²=D, and v−su=(−8−ku)D/17 vanishes modulo D because u≡−a and ku≡1/2≡−8 mod 17. Both legs exceed two for a≥3. Thus the entire infinite norm-three family on that changed slope also has true unrestricted minimum three. These are global height tests inside the explicit positive comparison model, not a global absolute-shtuka construction.

Exact replay below checks both shell predictions at 234 slopes with D≤801, factoring numerator norms to do all prime tests. It returns 208 norm-one and 112 norm-two marks.

```js
function pf(n){const z=[];for(let p=2;p*p<=n;p++)if(n%p===0){z.push(p);while(n%p===0)n/=p;}if(n>1)z.push(n);return z;}
let slopes=0,h1=0,h2=0,n5=[];
for(let D=5;D<=801;D+=4){
 const ds=pf(D);if(ds.some(p=>p%4!==1||D%(p*p)===0))continue;
 let t=Math.sqrt(D);
 for(let c=1;c<D;c++)if((c*c+1)%D===0){
  slopes++;
  let G;for(let u=1;u<t&&!G;u++)if(u%2===1){
   let v=Math.round(Math.sqrt(D-u*u));if(u*u+v*v===D&&v%2===0&&((v-c*u)%D===0||(v+c*u)%D===0))G=[u,v];
  }
  if(!G)throw Error('Gaussian pair');const [U,V]=G;
  let cnt=[0,0,0];
  for(let k=-1;k<=1;k++)for(let l=-1;l<=1;l++)for(let u=-Math.floor(2*t);u<=2*t;u++){
   if((u-k)%2||ds.some(p=>u%p===0))continue;
   for(let v=-Math.floor(2*t);v<=2*t;v++){
    if((v-l)%2||(v-c*u)%D)continue;
    let h=(u*u+v*v+D*(k*k+l*l))/(2*D);if(h!==1&&h!==2)continue;
    let x=(u*u-k*k*D)/4,y=(v*v-l*l*D)/4;
    let ok=[...new Set([...pf(Math.abs(x)),...pf(Math.abs(y))])].every(p=>{
     if(D%p===0)return false;
     const split=p===2?D%8===1:Array.from({length:p},(_,a)=>a).some(a=>(D-a*a)%p===0);
     return (split?x:y)%p!==0;
    });if(ok)cnt[h]++;
   }
  }
  if(cnt[1]!== (V===2?8:0)||cnt[2]!==((V===2||(U===1&&V%4===0)?2:0)+(D===5?16:0)))throw Error(D+':'+c+':'+cnt);
  h1+=cnt[1];h2+=cnt[2];if(D===5)n5.push(cnt.slice(1));
 }
}return {slopes,h1,h2,n5};
```
