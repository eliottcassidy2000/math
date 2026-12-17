# Exact prime-power valuation of the two-strip primitive grid

The [two-strip grid asymptotic](https://github.com/eliottcassidy2000/math/blob/7bff76e22f904f9f4821df491ee2c2721367ab30/research/ramanujan-mondrian-two-frame-grid-exact-exponential-growth.md) forces every large odd prime through n, and uses the odd lcm as an upper bound. The lcm is not always attained at prime powers. Here is a prime-by-prime exact formula for every n beyond the seed m (same parity). It also applies to the one-strip transpose ladder after grouping steps in pairs, with the appropriate seed in each parity.

For a prime p let V(t)=Σ_{j≤t}(-1)^{j+1}ν_p(j), let ε=1 if n is odd and −1 if n is even, and let w,h be the maximum denominator valuations among the seed widths and heights respectively (normalized to unit side). The formula is
```
ν_p(D_n) = max(
  0,
  max_{m≤t<n} ε(V(t)−V(n−1)),
  max_{m≤t<n} ε(V(n)−V(t)),
  w + ε(V(m−1)−V(n−1)),
  h + ε(V(n)−V(m))
).
```
The initial n=m case just uses the seed. The relevant exact denominator criterion uses all tile dimensions; positions are sums of dimensions along generic slices, as in the cited grid proof.

## Why the extrema are exact

From count j to j+2, an old width is multiplied by j/(j+1), and an old height by (j+1)/(j+2). At final n a seed tile therefore acquires the suffix valuations ε(V(n−1)−V(m−1)) and −ε(V(n)−V(m)). This accounts for the last two terms. For a pair of strips born at k, the bottom tile has birth size (1,1/k) and the right tile has (1/(k−1),(k−1)/k). Adding the later suffixes gives:
```
                    width                               height
bottom     ε(V(n−1)−V(k−1))                    −ε(V(n)−V(k−1))
right      ε(V(n−1)−V(k−2))                    −ε(V(n)−V(k−2)).
```
Their two lower endpoints k−2,k−1 range over every integer in [m,n−1]. Taking the greatest denominator valuation is therefore an equality, not a union bound.

## Odd primes away from the seed

For odd p, V(t)=Σ_{a≥1}(⌊t/p^a⌋ mod 2). This follows by summing the alternating signs of the multiples of each p^a; they have the parity of their multiplier. Suppose p>m and p does not divide any seed denominator. Put J=⌊log_p n⌋. The minimum of V in [m,n−1] is zero. Its maximum is J if n>p^J (take t=p^J), and J−1 if n=p^J (take t=p^(J−1) when J≥2; for J=1 the maximum is zero). In the seed p contributes zero on both axes, since every side has nonnegative valuation and some side on each axis must be a p-unit by a slice summing to 1.

If n is not a power of p, the exact valuation reduces to
```
n even: max(V(n−1), J−V(n)).
n odd:  max(J−V(n−1), V(n)).
```
If n=p^J it equals J directly from the formula. In particular for the certified 42-piece even seed, at n=1894 and p=43, both prefix counts V(1893),V(1894) are 1, so ν₄₃(D₁₈₉₄)=1, although the lcm through 1894 contains 43². At 1849 the whole second power is present in the odd ladder if its fixed seed is coprime to 43. Thus the prime-power readout can drop as the ladder grows even where the set of supporting primes grows. At p=2, V(t)=−ν₂(t!), so no search for the prefix extrema is needed there. None of this says these scales are globally minimal among all perfect square tilings.

## Replay of strip valuations, 42-seed parity
```js
function val(x,p){let v=0;while(x%p===0){x/=p;v++;}return v;}
for(const p of [2,3,5,43,47])for(let n=44;n<=2000;n+=2){
 const V=[0];for(let j=1;j<=n;j++)V.push(V[j-1]+(j%2?1:-1)*val(j,p));
 let best=0, sw=0,sh=0;
 for(let k=n;k>=44;k-=2){
  best=Math.max(best,-sw,val(k,p)-sh,val(k-1,p)-sw,val(k,p)-val(k-1,p)-sh);
  sw+=val(k-2,p)-val(k-1,p);
  sh+=val(k-1,p)-val(k,p);
 }
 let target=0;
 for(let t=42;t<n;t++)target=Math.max(target,V[n-1]-V[t],V[t]-V[n]);
 if(best!==target)throw Error([p,n,best,target]);
}
```
