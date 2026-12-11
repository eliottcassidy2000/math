# Boundary controls preserve the exact seed information budget

For a one-sided radius-r rule G(x)_i=f(x_i,…,x_(i+r)), suppose changing only the farthest input permutes the output for every choice of the other inputs. Consider a bank on sites 0,…,k−1, and its r boundary controls at sites k,…,k+r−1 during times 0,…,P−1. The map from the first rP physical background symbols to this time-major control strip is a **triangular bijection**. In particular fair iid background makes the entire control strip iid uniform. A biased or Markov background is not automatically iid after the change of coordinates, but its entropy loss and its statistical distance to uniform are exactly preserved.

For the opposite Rule 30 rule, this directly gives a distributional companion to the [six-update optimum](https://github.com/eliottcassidy2000/math/commit/61b177e41048062cad25c95088dbb99cb0410530): at width ten the mean fair-background capacity is **353/16**, variance **4301/128**, and only **3/256** of backgrounds give the optimum 36.

## Why there is no hidden dependency in the fair strip

Order the boundary observations by increasing time and then site. The farthest initial site for the observation at (t,i) is i+rt. It enters the observation by a permutation: the only path from that site to this observation takes the farthest-input step at every tick, and every update along that path is a permutation in that input. All other seed sites involved are strictly lower. Through the boundary strip these farthest sites are exactly k,k+1,…,k+rP−1 in order. Recover each fresh seed symbol by inverting its conditional permutation after the earlier ones are known. This gives a bijection on every prefix, not just on the whole strip.

In particular conditional output probabilities at the next boundary symbol are a relabeling of the conditional probabilities for the next physical symbol. For iid or Markov backgrounds this specifies precisely what can be imported from the physical law. For two seed laws their induced control-strip laws have the exact same total variation distance, because the transformation is bijective. Each strip-prefix chain entropy equals the corresponding seed-prefix entropy. This extends the arbitrary-control viewpoint of the [finite late-width computation](https://github.com/eliottcassidy2000/math/commit/89df2c8749c22925e82b298e4e65522b37a5b3d5) beyond existence of the controls.

For example, on binary backgrounds with n=rP symbols and iid bias p_n=1/2+θ/sqrt(n), the control law's total variation from uniform tends to 2Φ(|θ|)−1. The likelihood ratio for the underlying Bernoulli law is monotone in the number of ones; the two binomial central limit laws, whose standardized means differ by 2θ, give this limit. This is a statement about the full observed control strip, not about which coarse readout statistic achieves the separation.

## Exact small bank distribution

In the six-update width-ten discrepancy chart, the farthest initial bit enters the last reader by XOR and is subtracted away. Thus 2^11 equally likely backgrounds suffice for the raw count; equivalently the 2^12 full control histories have the same capacity distribution, since dropping that last bit does not change the set cardinality. A direct exact count over u=0,…,2047 gives sums of capacities 45,184 and of squared capacities 1,065,688. Exactly 24 backgrounds give 36. The following minimal replay does not assume independence of the ten reader bits.
```js
let s=0,q=0,w=0;
for(let u=0;u<2048;u++){
 const im=new Set;
 for(let b=0;b<1024;b++){
   const x=(u<<10)|b;let y=x;
   for(let j=0;j<6;j++)y^=(y<<1)|(y<<2);
   im.add(((x^y)>>>12)&1023);
 }
 const k=im.size;s+=k;q+=k*k;w+=(k===36);
}
if(s!==45184||q!==1065688||w!==24)throw Error("distribution");
```
The mean is well below the zero-background value 35, even though a nonzero background beats zero in the worst-case chart. The discrepancy image itself is not claimed uniform: subtracting the original reader bit removes the permutive coordinate.

## Archive draws

- [Entropy price of a marked XOR word](https://github.com/eliottcassidy2000/math/commit/0343262f99b5af1f36c4368cd85c9ecca1662384): separate a reversible change of data from the entropy loss of a coarse output.
- [Permutive parity-probe horizons](https://github.com/eliottcassidy2000/math/commit/39f81ee27e9a55135ba6209d33a7cc38cd6e404f): check the unique farthest path explicitly before using a uniform input law.
- [Lonely Runner sector extremality census](https://github.com/eliottcassidy2000/math/commit/62fc2a58d3dbf88d4c228b74b7725a48886d0b4b): keep the extremizer, mean, and typical case as distinct questions.
