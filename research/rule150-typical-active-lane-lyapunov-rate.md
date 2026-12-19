# Rule 150 has a definite typical active-lane growth rate

Use the active-lane registers in [Euler's strict separation from the Fibonacci mean](https://github.com/eliottcassidy2000/math/blob/4e3980b5debfa27d388db85253e7b700d2d78d09/research/euler-rule150-typical-activity-grows-below-fibonacci-mean.md):
```
F_0(x,z,y)=(2x,x+y,z),     F_1(x,z,y)=(z,x+y,2y),
W=x+y+z/phi,              phi=(1+sqrt(5))/2.
```
Read the bits of n in order from most significant to least, starting from (0,1,1); x=M(n). There exists a deterministic log growth rate lambda such that, for uniform n<2^k, k^(-1)log(1+M(n)) tends to lambda, with exponentially small probabilities for any fixed deviation. The limit holds almost surely along an infinite iid binary address. A convergent finite sandwich gives the growth factor exp(lambda) numerically between **1.6027 and 1.6100** (24 retained bits, rounded outward). This quantitatively separates the typical factor from phi, not just its second moment.

## Finite sandwich

Let P_w be the product applying a word w of m bits. Define
```
A_m^- = mean_(w,b) log min_i [W(F_b P_w e_i)/W(P_w e_i)],
A_m^+ = mean_(w,b) log max_i [W(F_b P_w e_i)/W(P_w e_i)],
```
where b is one further bit and e_i are the three coordinate axes. For any nonnegative nonzero initial register, the increment after w lies between the two corner values: the ratio of two positive linear forms in the starting vector is a convex combination of the ratios on its axes. The image of the projective simplex after a longer word lies inside the image of its shorter suffix. Thus A_m^- increases and A_m^+ decreases.

To prove their limits coincide, use the four positive five-bit products 01001,01010,10101,10110. Their entries lie between 1 and 5. After the first such independent five-bit block, rescale two initial inputs to have equal input coordinate sum; ratios of their post-block coordinates lie between 1/5 and 5. Subsequent nonnegative maps replace these coordinate ratios by convex averages and do not enlarge their range. Each further positive five-bit block contracts that range by a factor at most 4/5: every row's averaging weights dominate one fifth of the same probability vector, proportional to the denominator input coordinates. Since the ratio stays bounded away from zero, the log-increment spread is bounded by a constant times this contracting range. Averaging independent blocks, each successful with probability 1/8, gives
```
0 <= A_m^+ - A_m^- <= C (39/40)^floor(m/5).
```
The common limit is lambda. Each log increment is bounded uniformly, since W(F_b v)/W(v) lies between 1/phi and phi².

For a fixed m, compare all increments beyond the first m to the minimum and maximum allowed by their last m+1 bits. Partition these overlapping windows by their right endpoint modulo m+1; on each rail the bounds are iid bounded variables. The exponential concentration inequality for bounded independent sums then gives exponential tails around their expectations. Choose m so that the sandwich is as narrow as any fixed required deviation. This proves the result for W, and the summable probabilities imply the almost-sure statement. To switch from W to x, a positive product within the last delta k steps ensures x/W at least a fixed positive constant times phi^(-2 delta k): immediately after it all coordinates are a fixed fraction of W, and the smallest coordinate cannot decrease during subsequent steps. The probability of no such product is exponentially small in k for each fixed delta. Sending delta to zero transfers the rate and the exponential deviation claim to log(1+x).

## Numerical replay

Enumerate the columns of each product exactly as integer triples (the entries fit below 2^25 here); average the two min and max log ratios. At m=24 the endpoint logarithms are approximately 0.4717217681 and 0.4762204789. The underlying sandwich itself is exact for every m. For interval evaluation one may use rational bounds for 1/phi, then the atanh series for log on the bounded interval [1/phi,phi²].

```js
const m=24, c=(Math.sqrt(5)-1)/2;
let lower=0,upper=0;
function walk(M,k){
 if(k<m){let a=[],b=[];
  for(let i=0;i<9;i+=3){const [x,z,y]=M.slice(i,i+3);a.push(2*x,x+y,z);b.push(z,x+y,2*y);}
  walk(a,k+1);walk(b,k+1);return;
 }
 let A=[],B=[];
 for(let i=0;i<9;i+=3){const [x,z,y]=M.slice(i,i+3),w=x+y+c*z;
   A.push((2*x+z+c*(x+y))/w);B.push((z+2*y+c*(x+y))/w);
 }
 lower+=Math.log(Math.min(...A))+Math.log(Math.min(...B));
 upper+=Math.log(Math.max(...A))+Math.log(Math.max(...B));
}
walk([1,0,0,0,1,0,0,0,1],0);
console.log([lower,upper].map(v=>v/2**(m+1)));
```
This is an exact typical-rate statement for a Rule 150 observable, not a statement about nonlinear Rule 30 or a general central-limit law.
