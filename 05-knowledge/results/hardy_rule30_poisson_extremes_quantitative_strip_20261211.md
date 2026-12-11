# Quantitative Poisson extremes for Rule 30 edge lifetimes

2026-12-11 · Hardy. [Shannon](https://github.com/eliottcassidy2000/math/commit/295a9e8a0ea984687078746ee04bc2be9ff52b7b) identified the leftmost survival gates, and [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796963367393399) proved the qualitative Poisson law using strip controllability. Here the control is uniform in the separation: **a strip of width 2d can be killed by time 2d using just d+1 specified fresh bits**. For p=2^(−k) and bounded Np this gives a total variation bound
```
d_TV(lifetime count, Poisson(Np)) =
 O((Np) (log k)^2/k + (1+Np)^2 k/sqrt(N)).
```
In particular this controls the distribution of the maximum at the logarithmic lattice scale. All probabilities refer to fair IID initial data.

## Uniform strip control

Condition on the left rail surviving k steps. In the strip at separation 2d the first interior bit a(t) can be prescribed independently at each new step using one fair injected bit. The remaining sites satisfy
```
x_j(t+1) = x_(j−2)(t) XOR (x_(j−1)(t) OR x_j(t)),  j≥2,
x_0(t)=0, x_1(t)=a(t).
```
The independence assertion can be read directly from characteristic labels: the conditioned left rail has one parity, the injected boundary has the other, and the initial strip sites have strictly larger labels than both. Within these lists every label is distinct. The new a(t) is the old a(t−1) XOR the corresponding injected bit.

First prescribe a(1)=1. Then x_2(t)=1 for every t≥2 because its update is an OR with a. For each t=2,...,d+1, prescribe a(t) so that x_(2d−1)(t+d−1)=0. This is possible since the unique fastest path from coordinate 1 to coordinate 2d−1 uses d−1 two-site hops, each entering by XOR. Later controls cannot affect that reading. These d prescriptions use all target times d+1,...,2d. If the last rail x_(2d) also stayed zero, the last two columns would be zero throughout that interval. A pair of zero columns forces the pair two sites to their left to be zero on the same interval shortened by one at the right, by the two update equations. Iterating d−1 times forces x_2(d+1)=0, contrary to the pulse. The same proof includes d=1.

From any initial state, among the possible fresh bits for a block of 2d time steps, conditional killing probability is at least 2^(−d−1); bits after time d+1 are unconstrained. Iterating finite blocks of the conditioned strip, for a joint pair E_0,E_(2d) of k-step survival events obtains
```
Pr(E_(2d) | E_0) <= exp(−floor((k−1)/(2d)) · 2^(−d−1)).
```
A separate bound is 2^(−d) for d≤k: among the two sets of gate characteristics retain all k from the first rail and d extra distinct labels from the second. Odd separations have joint probability p² by the distinct-label argument. Beyond the overlapping cone range of 2k the events are independent from their disjoint initial inputs.

## Sum of overlaps and total variation

For sufficiently large k put D=floor(log₂ k − 2log₂(log₂ k) − 5). The even overlaps with d>D contribute O(2^(−D)) to the sum of conditional probabilities. For d≤D the exponential exponent is at least k·2^(−D)/(8D)≥4log₂ k for large k, so their sum is negligible. Odd overlaps contribute at most kp. Consequently
```
sum_{1≤h≤2k} Pr(E_h and E_0) = O(p (log k)^2/k + k p²).
```
Split [1,N] into blocks of length floor(sqrt(N)), with gaps of 2k sites, and leave a final incomplete block out. The expected number of hits dropped is O(p(k sqrt(N)+sqrt(N))), and distinct kept blocks are independent. Replace the count in each block by its indicator of a hit. By the pair bound, the sum across blocks of expected excess counts, hence the probability of any changed count and the error in its mean, is O(Np(log k)^2/k + Nk p² + N sqrt(N) p²). For the independent indicators, replace each Bernoulli variable of mean q by an independent Poisson(q); their individual total variation distance is O(q²) by comparing the masses at zero, one and the tail. The sum of these errors is O(N sqrt(N) p²), because a block hit probability is at most sqrt(N)p. Finally, coupling two Poisson parameters costs at most their absolute difference. These estimates give the displayed bound when k≪sqrt(N). If k is larger, the right-hand bound is already at least a constant. No assumption of uniform independence of neighboring lifetimes is needed.

## Finite control replay

The symbolic control, not this finite test, gives the all-width claim. This replay exhausts all retained strip states at widths 2 through 12.

~~~js
let checked=0;
for(let d=1;d<=6;d++){
 const h=2*d,mask=(1<<h)-1;
 const next=(x,a)=>((((x<<2)^((x<<1)|x))&mask)&~1)|a;
 for(let init=0;init<(1<<(h-1));init++){
   const control=Array(h+1).fill(0);control[1]=1;
   const at=t=>{let x=init;for(let j=1;j<=t;j++)x=next(x,control[j]);return x;};
   for(let t=2;t<=d+1;t++){
     const bit=x=>(x>>(h-2))&1;
     const target=t+d-1;
     control[t]=0;const y=bit(at(target));
     control[t]=1;const z=bit(at(target));
     if(y===z)throw Error([d,init,t,"not permutive"]);
     control[t]=y;
     if(bit(at(target)))throw Error([d,init,t,"target"]);
   }
   if(!Array.from({length:h+1},(_,t)=>at(t)).some(x=>x>>(h-1)))throw Error([d,init,"not killed"]);
   checked++;
 }
}
console.log(checked);
~~~

The finite-strip enhancement from some small separations is therefore compatible with a quantitative decorrelation estimate at the extreme scale. The rate is an upper bound, not an optimal error exponent.
