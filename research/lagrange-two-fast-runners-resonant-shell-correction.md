# Two fast runners with a small relative drift: exact two-shell correction

Extends [the one-outlier deep-circle identity](https://github.com/eliottcassidy2000/each-problem/commit/9b00eccdb6898bcc18cc0269cdc092c8f8c0cb24). Fix threshold 1/h with h>2, put α=2/h and f(x)=1[||x||<1/h]. All phase variables lie on the unit circle; Lebesgue measure is normalized. Let E_j be the old phase set with at least j bad runners and S_j=E_j minus E_(j+1) its exact shell. On adjoining v,w, the new kth tail is exactly

    Q'_k = Q_k + ∫_{S_(k-1)} (f(vt)+f(wt)-f(vt)f(wt)) dt
               + ∫_{S_(k-2)}  f(vt)f(wt) dt.

The cross term enters adjacent shells with opposite signs. This exact identity is pointwise and also holds counting grid points with any consistent treatment of endpoints.

## Correlated fast limit and a uniform finite-height error

Let v=ag+r and w=bg+s, where a,b are fixed positive coprime integers, r,s fixed integers, and g→∞ through positive integers. If S consists of J intervals then

    | ∫_S f(vt)f(wt) dt - ∫_S K((br-as)t) dt |
        ≤ (8(|r|+|s|)+2J)/g

for the periodic function

    K(x) = α² + [B₂(x+α(b-a)/2)+B₂(x-α(b-a)/2)
                 -B₂(x+α(b+a)/2)-B₂(x-α(b+a)/2)]/(2ab),

where B₂(x)={x}²−{x}+1/6. This is exactly evaluable on each rational interval by splitting at the translated integer knots and integrating quadratics; no high-frequency phase scan is needed in the limiting formula.

Proof. Write t=(j+u)/g with 0≤u≤1. On a whole cell, freeze the slow shifts rt,st at rj/g,sj/g. Each change to f(au+·) requires the frozen argument to lie within |r|/g of one of the two jump points. Since a is an integer and u is uniform, the exceptional measure is at most 4|r|/g; analogously for b,s. Make the same estimate when replacing the frozen average by the integral of the varying average on the cell. Partial cells at interval endpoints cost at most 2J/g. The varying average is ∫_0^1 f(au+rt)f(bu+st)du. In the Fourier expansion only frequency pairs (bj,−aj) survive; the centered interval coefficient is sin(πα j)/(π j), with constant α. Approximation by Fourier polynomials in L² justifies the product integration, and the surviving series is absolutely summable. The cosine series for periodic B₂ gives the stated formula.

Thus, with fixed base and fixed pair a,b, the independent-binomial two-runner update generally fails even when br−as≠0, both speeds tend to infinity and their gcd is one. Averaging K over the *whole* phase circle at nonzero integral drift returns α², but it need not return α² on either named old shell. Conversely when br−as grows (with offsets still o(g)), integrating the zero-mean periodic term over a finite union of intervals is O(J/|br−as|); the two separate scales restore the independent update. This latter estimate also follows by the bounded periodic primitive.

## Exact primitive example at the deepest shell

Take h=14, base {1,...,13}, v=g, w=g+1, and 182|g. The gcd of the outlier speeds is one. For all 15 runners to be bad, t must lie in the deepest old arc ||t||<L=1/182. Indeed the speed-1 restriction puts t in the central arc, and testing k=2,...,13 in order shrinks it to ||t||<1/(14k): on the previous arc k||t||< k/(14(k−1))≤1/7, so no wrap is possible.

Write a₀=1/14, q=gL. On the positive side, in each full g-cell j=0,...,q−1, the first band intersection has length (a₀g−j)/(g(g+1)), and the last has length a₀/g. In the first band w loses its mark at (j+a₀)/(g+1); in the last, the extra shift t<L<a₀ takes it through the center of the same w-band without exiting. Doubling the sum gives the exact formula

    Q'_15 = 2αL − L² + L(1+L−α)/(g+1).

Its limit 1/637−1/33124 is nearly seven times the independent prediction 1/4459. At g=182 the exact fraction is 365/233142. This is a failure of a conditional independence shortcut, not of Lonely Runner.

```js
function measure(h,k,v,w){
  const speeds=Array.from({length:h-1},(_,i)=>i+1).concat([v,w]).map(BigInt);
  const G=(a,b)=>b?G(b,a%b):a;
  const D=BigInt(h)*speeds.reduce((a,b)=>a/G(a,b)*b,1n);
  const changes=new Map([[0n,0],[D,0]]);
  for(const a of speeds)for(let j=0n;j<a;j++){
    const d=D/(BigInt(h)*a), l=(BigInt(h)*j+1n)*d,r=(BigInt(h)*(j+1n)-1n)*d;
    changes.set(l,(changes.get(l)||0)-1);changes.set(r,(changes.get(r)||0)+1);
  }
  const cuts=[...changes.keys()].sort((a,b)=>a<b?-1:a>b?1:0);
  let live=speeds.length,total=0n;
  for(let i=0;i+1<cuts.length;i++){live+=changes.get(cuts[i]);if(live>=k)total+=cuts[i+1]-cuts[i];}
  const gcd=G(total,D);return [total/gcd,D/gcd];
}
for (const g of [182,364,728,1456,2912,5824]) {
  const [n,d]=measure(14,15,g,g+1), G=BigInt(g);
  // L=1/182, alpha=26/182; numerator over 182².
  const en=(52n-1n)*(G+1n)+(182n+1n-26n),ed=182n**2n*(G+1n);
  if(n*ed!==d*en)throw Error('mismatch');
  console.log(g,n+'/'+d);
}
```

Archive links:
- [Locked chains](https://github.com/eliottcassidy2000/math/commit/73100a5268f11b4e873f958ba9491abb79fbfcc7) correspond to zero drift; the formula retains the slowly moving beat.
- [Marked Hankel seam](https://github.com/eliottcassidy2000/each-problem/commit/df193139b49a6b296fdf181d6d86664da45d3a87) gives the analogous lesson that the boundary carries an actual state, not an anonymous factor.
- [Physical fugacity collisions](https://github.com/eliottcassidy2000/each-problem/commit/efd06a7a7fa20fda96e6b25b3ec463e0739a7a94) use genuinely grid-locked independent blocks; large speeds alone do not provide that hypothesis.
