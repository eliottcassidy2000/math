# Exact binomial carry gaps sharpen finite auxiliary-staircase obstructions

[Neményi's two-monomial witness](https://github.com/eliottcassidy2000/math/blob/43b120367f8c000ee3139722dfda6bac737055e3/research/nemenyi-bsd-simplex-automatic-cancellation-binomial-obstruction.md) lets a binomial coefficient contribute actual q-adic precision. The [finite half-box argument](https://github.com/eliottcassidy2000/math/blob/ac8761c6950866e8c883abc14d42cea1ce5468e9/research/erdos-bsd-finite-power-staircase-lower-bound-no-intercept-assumption.md) removes intercept hypotheses for termwise tests. Here the two combine through an exact digit law, yielding a finite bound with actual powering and no intercept assumption.

Let q be prime and m=floor(log_q K). For an integer c in [0,m], call j in [0,K] cheap when v_q(C(K,j))≤c. Put g=q^(m−c) and r=K mod g. Then the **largest gap between consecutive cheap indices is exactly g−r**.

## Exact digit gap

Write K=gA+r. For any block i=0,…,A, the index gi+u is cheap whenever the base-q digits of u are coordinatewise at most the digits of r. Indeed subtracting u from r has no borrow; the upper subtraction A−i has at most c borrows because A has c+1 digits. The allowed low-digit choices include 0 and r. Inside each block the largest gap is at most g−r. To see this, if r>0 let q^a be its top place. Adjacent digit-bounded choices that advance place h have gap q^h−(r mod q^h), at most q^a−(r mod q^a)≤g−r. The gap from gridded endpoint gi+r to the next block's zero is exactly g−r.

For sharpness take i=A mod q^c. If u>r, a low-digit borrow crosses into the upper block. The lower c digits of i agree with A, so this borrow propagates through all c upper positions before the leading digit clears it. Kummer's count is therefore at least c+1. There is no cheap interior index between gi+r and g(i+1). Both endpoints are cheap, so this is a gap attaining the bound, also when g−r=1.

## Uniform certificate for actual powers

Suppose every form in an upward-closed monomial lattice I has its K-th power in (q^X,Φ^Y), where distinct powers of the monic page variable can be tested independently. This promise in particular applies to two allowed monomials, or their homogenizations on the chart. Then the number of excluded exponent cells is at least
```
max_(0≤c≤m)  2Y (X−c)_+ / (K + Δ_c)^2,
Δ_c = q^(m−c) − (K mod q^(m−c)).
```
Multiply by the page degree for complete coefficient pages. For a fixed c<X, normalize the two budgets per K to (X−c)/K and Y/K. Clip to the square [0,2β]² with β<K/(K+Δ_c). If its allowed convex hull meets the inner square [0,β]², a boundary point is a mixture of two allowed generators. Round its mixing index to the nearest cheap j: the change in either normalized coordinate is at most βΔ_c/K, leaving both strictly below one. Distinct Φ pages give an isolated term in the actual two-term power. Its binomial adds at most c precision, which leaves its valuation below X and its page below Y. If the two generators share a page, use just the one with lower q-exponent instead. Thus the inner square is disjoint from the clipped upward hull, and its center separator forces half the clipped square to be forbidden. Letting β tend to its upper bound proves the formula. As before, all pages used for this lower bound lie in the explicitly clipped range; no global intercept is needed.

At K=q^e−1 the gap Δ₀ is one, so the full termwise half-box lower bound survives without paying any carry allowance. At K=q^e, Δ_c=q^(e−c): spending one digit buys exactly a factor q in the spacing available to the rounded binomial witness. This is a finite tradeoff, not a prohibition on a specially chosen form's cancellations or a new arithmetic transfer theorem.

## Replay

```js

function val(N,j,q){let t=0;for(let x=q;x<=N;x*=q)t+=Math.floor(N/x)-Math.floor(j/x)-Math.floor((N-j)/x);return t;}
for(const q of [2,3,5,7,11])for(let N=1;N<=500;N++){
 let m=0;while(q**(m+1)<=N)m++;
 for(let c=0;c<=m;c++){
  const g=q**(m-c),r=N%g,i=Math.floor(N/g)%(q**c);
  let prev=0,max=0;
  for(let j=1;j<=N;j++)if(val(N,j,q)<=c){max=Math.max(max,j-prev);prev=j;}
  if(max!==g-r)throw Error([q,N,c,max,g-r]);
  for(let j=g*i+r+1;j<g*(i+1);j++)if(val(N,j,q)<=c)throw Error("witness");
 }
}

```
