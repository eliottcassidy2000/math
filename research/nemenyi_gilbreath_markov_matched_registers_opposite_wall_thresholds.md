# Every short mark word can agree while the cap-three survival threshold reverses

This extends the [hidden-Markov wall criterion](https://github.com/eliottcassidy2000/math/blob/b790bbdb0c2c3b3e7108bb322547ea06adfc2cb6/research/gilbreath-cap-three-hidden-markov-critical-poisson-law.md). In that model the failure rate at interval length k depends on the Perron root of the zero-emission matrix, not merely on mark density. For every prescribed m, there are two strictly positive finite hidden chains whose visible words of every length up to m have exactly the fair iid law. The two hidden chains even have the same absolute eigenvalue spectrum, with multiplicities. Nevertheless one has zero-run rate below 1/2 and the other above 1/2. This applies to the synthetic cap-three mark, not to prime inputs or to an untrimmed height bound.

## The marked register

The state is an m-bit queue; emit its last bit. With probability h∈(0,1) replace the state by a new uniform queue, independently. Otherwise shift left and append the discarded bit with probability q, its complement with probability 1−q. The reset makes every entry of the transition matrix at least h/2^m. The uniform distribution is stationary: a shift with fixed feedback bit is a permutation.

On a stretch of at most m emissions with no reset, the emitted bits are distinct coordinates of the initial uniform queue, with independent feedback flips where applicable. Conditioning on any reset pattern decomposes a short visible block into independent pieces of this kind. Thus every word of length j≤m has probability 2^−j, and every rule on such a visible block has its exact iid distribution. In particular every self-contained m-site binary tournament chart or Pascal read, even if adaptively selected *within* that fixed block, has the same law in both models. This does not claim independence between overlapping or distant blocks. In the four-vertex chart with two disjoint marked arcs, the two directed-triangle inputs are the discarded and appended bits; their XOR (the feedback flip) retains what the isolated queue word cannot see. See [the archived marked four-vertex gate](https://github.com/eliottcassidy2000/math/commit/294b66163d8c4149ce7114802379b5b0d5076e4b).

## Full mixing moduli agree

For a subset S of queue coordinates, let χ_S be its binary sign character. The no-reset operator rotates S by one place, multiplying by 2q−1 precisely when S meets the newly appended coordinate. Over m iterations each selected coordinate crosses the feedback port once, so the m-th power acts by (2q−1)^|S|. More exactly each orbit of subsets is a weighted cyclic permutation matrix; its eigenvalues have common modulus equal to the geometric mean of its edge-weight moduli. Reset kills every nonconstant character and multiplies the restriction of the original operator to this subspace by 1−h. Therefore q and 1−q have identical absolute spectra, with largest nontrivial modulus (1−h)|2q−1|^(1/m). We do not claim the signed or complex spectra agree.

## The killed Perron root separates them

An unbroken stationary segment of ℓ zeros has probability a_ℓ=2^−min(m,ℓ) q^max(ℓ−m,0): after m zeros the queue is zero and each additional zero needs a copy. Write s=(1−h)z and
```
A(z) = [ Σ_{j=1}^{m−1} (s/2)^j + (s/2)^m/(1−sq) ] / (1−h).
```
Here the ℓ-th coefficient includes the ℓ−1 transitions with no reset inside its segment. An arbitrary all-zero word splits at the intervening resets; every split contributes an independent new segment and one factor h. Hence the generating function for nonempty all-zero words is A(z)/(1−hA(z)). Since coefficients are positive and A increases from zero to infinity before its first positive pole, the smallest positive singularity is the unique z*=1/ρ with hA(z*)=1. Equivalently this is the Perron rate of the positive killed submatrix on states ending in zero. The numerator does not cancel at that point. Increasing q strictly increases A(z) within its common convergence range and moves its pole weakly left; the positive root therefore moves strictly left. At q=1/2 the visible law is iid at all lengths, so ρ=1/2. Thus q<1/2<1−q straddles the wall threshold.

For fixed m=4, h=1/10 and q=1/4 versus 3/4, the two rates are 0.3807437260 and 0.6912315457; their common nontrivial mixing modulus is 0.7568067737. In a model ledger with record increments of order 2^k and no infeasibly short test, the published criterion Σ ΔL_k k^e ρ^k converges on the first tape and diverges on the second, for every fixed e. The robust survival probabilities are consequently positive and zero respectively. Matching an arbitrarily long list of short-window marginals and even the hidden mixing-rate moduli does not settle the test. When testing actual primes, retain the marked *length* of long zero runs and their anchored frequencies; do not substitute this example for a prime law.

## Independent numerical replay

The second computation iterates the killed transition on the states ending in zero, indexed as 2j. It does not use the generating function. Agreement was checked for 35 combinations, including q=1/2.

```js
function rho(m,q,h) {
  let lo=(1-h)*q, hi=1;
  for(let i=0;i<70;i++) {
    const x=(lo+hi)/2,s=(1-h)/x;
    let a=(s/2)**m/(1-s*q);
    for(let j=1;j<m;j++)a+=(s/2)**j;
    if(h*a>1-h)lo=x;else hi=x;
  }
  return (lo+hi)/2;
}
function killed(m,q,h){
  const n=2**m, b=n/2;
  let v=Array(b).fill(1), r=0;
  for(let i=0;i<250;i++){
    const mean=v.reduce((a,x)=>a+x,0)/n;
    const t=v.map((_,j)=>h*mean+(1-h)*(2*j<b?q:1-q)*v[(2*j)%b]);
    r=Math.max(...t);v=t.map(x=>x/r);
  }
  return r;
}
for(let m=1;m<=7;m++)for(const q of [.2,.25,.5,.75,.8]){
  const a=rho(m,q,.1),b=killed(m,q,.1);
  if(Math.abs(a-b)>1e-11)throw Error([m,q,a,b]);
  if(q===.5&&Math.abs(a-.5)>1e-11)throw Error('fair');
}
console.log([.25,.75].map(q=>[rho(4,q,.1),.9*.5**.25]));
```
