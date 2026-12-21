# Seven-clock: precisely two Pareto vectors at every integer mass

[Euler's mass-two example](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md) uses the two marked sets of characters {2,4} and {3,6} on C₇. Its two orbit budgets are sums of minus the logarithm of the normalized Fourier magnitudes. The same Pareto frontier holds at **every** integer mass m≥2, among all nonconcentrated nonnegative integer tapes of mass m, not just two-site tapes.

Set a=1−cos(2π/7), b=1−cos(4π/7), c=1−cos(6π/7), in strictly increasing order, and f(x)=−½ ln(1−2(m−1)x/m²). The two Pareto vectors are
```
distance ±2: (f(a)+f(c), f(a)+f(b)),
distance ±3: (f(a)+f(b), f(b)+f(c)),
```
realized by a single outlier of weight 1 beside weight m−1. Distance ±1 gives (f(b)+f(c), f(a)+f(c)) and is dominated by ±2. Each two-site tape is dominated by the single-outlier tape at its distance, because its product of atom weights is at least m−1. Thus the only issue is whether three or more sites can beat the two vectors. In fact **distance ±2 dominates every tape using at least three sites**.

## Uniform comparison for m≥6

For a tape with weights w_i, put S_k=Σ_(i<j) w_i w_j [1−cos(2πk(i−j)/7)]. Its squared normalized Fourier magnitude is 1−2S_k/m². Either orbit has S_k+S_l≥(a+b)P, where P=Σ_(i<j)w_iw_j. With three sites, P≥2m−3, by maximizing the sum of squares of the weights with the other two weights at least one. Use only P≥2m−4. Arithmetic–geometric mean then bounds the **product of squared magnitudes** on either orbit by (1−(a+b)P/m²)² (the average is nonnegative). In particular it is at most (1−1.598(2m−4)/m²)². Larger products are less leakage.

The smaller squared-magnitude product among the two coordinates of distance ±2 is (1−2(m−1)a/m²)(1−2(m−1)c/m²), bounded below by replacing a,c by 0.377,1.902. The rational comparison needed for m≥6 reduces to the nonnegativity of
```
 (1000m²−754(m−1))(1000m²−3804(m−1))
                    − (1000m²−1598(2m−4))².
```
After cancellation this is cubic in m. Its Newton forward coefficients at m=6 are 8,282,744; 65,600,632; 45,883,600; 11,004,000, all positive, proving it on the whole ray without numerical logs. The rational intervals a∈(0.376,0.377), b∈(1.222,1.223), c∈(1.900,1.902) follow by substituting 2(1−a), 2(1−b), 2(1−c) into the root isolation intervals of x³+x²−2x−1; the three disjoint intervals each bracket a root.

## Exact short-mass check

For m=3,4,5, rotate a maximum weight to coordinate zero. The three-or-more-site representative counts are 15,35,80, counting tied maxima with this convention. The following comparison uses outward integer bounds for every product, even if an exact product vanishes. m=2 has no such tapes.
```js
const lo=[0,376,1222,1900,1900,1222,376];
const hi=[0,377,1223,1902,1902,1223,377];
const orbits=[[2,4],[3,6]];
for(let m=3;m<=5;m++){
 const base=1000*m*m;
 const target=orbits.map(K=>K.map(k=>base-2*(m-1)*hi[2*k%7]).reduce((x,y)=>x*y));
 let count=0;
 function go(v,n){
  if(v.length<6){for(let i=0;i<=n;i++)go([...v,i],n-i);return;}
  const w=[...v,n];
  if(w[0]!==Math.max(...w)||w.filter(x=>x>0).length<3)return;
  count++;
  for(let t=0;t<2;t++){
   let product=1;
   for(const k of orbits[t]){
    let u=0;for(let i=0;i<7;i++)for(let j=0;j<i;j++)u+=w[i]*w[j]*lo[k*(i-j)%7];
    product*=base-2*u;
   }
   if(product>target[t])throw Error(w);
  }
 }
 go([],m);if(count!==[15,35,80][m-3])throw Error(count);
}
```
The two surviving one-outlier vectors are incomparable for every m, since f is strictly increasing, and distance ±2 always has the smaller scalar sum. So the joint gap persists with integer mass arbitrarily large. This is a finite-clock Fourier model, not a claim about actual consecutive primes or about arbitrary marked groups.

[Weil independently obtained the same Pareto frontier](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md) by classifying unsigned pair counts. The comparison here in addition uses the **same** distance-2 witness to dominate every tape with at least three occupied sites.
