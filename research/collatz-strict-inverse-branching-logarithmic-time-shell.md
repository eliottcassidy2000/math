# Strict inverse branching gives logarithmic-time physical ancestors in every dyadic shell

2026-12-26. The [finite min-bank physical frontier theorem](https://github.com/eliottcassidy2000/math/commit/a29180d5afd8b61b2b1a1f58944506791b1259cc) can be strengthened without increasing its finite bank depth. Retain its exact assumptions: positive odd unit inverse edges u=(2^e w-1)/3 with 1≤e≤E, residue potential U(w)>0 bounded above/below, and

    sum_u (w/u)^p U(u)/U(w) ≥ λ > 1,   0<p<1.

A fixed nonperiodic seed w0 reaching a target a is used. Put A=2^E/3>1.

**Theorem.** For every C>(1-p)/ln λ, every sufficiently large X has at least c X^(p+ln λ/ln A) distinct integers in (X/2,X] that reach the target a with all ordinary intermediate values ≤X and within

    [1+(1+log2 3) C ln 2] log2 X + O(log log X)

ordinary iterations. Here c>0 depends on the seed, bank and C. In particular the previously proved X^p count can be required to have logarithmic ordinary stopping time, and the strict margin yields a small uniform exponent improvement. No assertion is made about all integers.

## 1. Normalize the physical weights, not the finite residue chain

Write W(w,u)=(w/u)^p U(u)/U(w), Q(w)=sum_u W(w,u)≥λ, and use transition probabilities W(w,u)/Q(w). This is an actual backward walk through positive integers. Stop when the first odd endpoint exceeds Y, with Y≥w0. As in the original proof, all tree vertices are distinct because the forward odd map is deterministic and w0 is nonperiodic; the internal tree has at most Y nodes, and the first-exit frontier is finite. Every path of length d ending at m has probability at most

    λ^(-d) (w0/m)^p U(m)/U(w0).

We do not replace the physical integer m by a residue or assume uniformity in its congruence class.

If D is the first-exit depth, for integer n≥0 the event D>n consists of distinct endpoints m≤Y at depth n. Summing their probabilities over those literal integers gives

    Pr(D>n) ≤ λ^(-n) w0^p (Umax/U(w0)) sum_(m≤Y) m^(-p)
            ≤ const · λ^(-n) Y^(1-p)/(1-p).

Take n=ceil(C ln Y). The right side tends to zero; hence at least half the exit probability resides on paths with D≤n for all sufficiently large Y. This uses actual endpoint uniqueness, not a bound on the number of possible words.

Every exiting endpoint has Y<m≤AY, and each edge grows by at most A. Thus d>log(Y/w0)/log A. Its individual path probability is at most

    (Umax/U(w0)) (w0/Y)^(p+ln λ/ln A).

The probability mass ≥1/2 now forces at least a constant times Y^(p+ln λ/ln A) distinct short-depth physical frontier endpoints. Taking Y=X/2^E ensures all intervening ordinary values are ≤X, including each value 3u+1. The seed's fixed orbit to a is absorbed into the threshold.

## 2. Ordinary time and dyadic shell

For one inverse edge, 2^e w=3u+1, so

    e=log2(u/w)+log2 3+log2(1+1/(3u)).

Summing along the path to m gives total ordinary time (d odd steps plus all halvings)

    log2(m/w0)+(1+log2 3)d+Σ_u log2(1+1/(3u)).

The correction is O(log(d+1)) by log(1+x)≤x and distinct positive integer u (the sum of d distinct reciprocal positive integers is at most the harmonic number H_d). Therefore d≤ceil(C ln Y) gives the claimed logarithmic time with only O(log log X) correction. This is much sharper than simply multiplying depth by E+1.

For each odd frontier endpoint m, choose the unique nonnegative integer j with X/2<2^j m≤X. Since m>Y=X/2^E, j≤E, and the initial j ordinary halves stay ≤X. The map m↦2^j m is injective by the unique odd part. Thus all counted starting values may be put into the same outer dyadic shell, not merely some interval of bounded multiplicative overshoot. No uniform count in a shorter fixed relative-width shell is claimed.

## 3. Certified constants, and an interface for larger banks

For the previously replayed k=12 bank with z=11/20, σ=.38775, E=40, p=−log2(.55), one may take λ=1.00015 by the following purely integer comparison (not relying on transcendental rounding). The numerical exponent improves from .86249647625 to at least .86250210, with conservative C=1000 giving ordinary time ≤1800 log2 X for all sufficiently large X.

The same theorem applies to any independently established stronger bank. For example a bound σ=.37664 at z=.54 with E=40 gives λ≥1.00016, by the same scalar comparison. Its exponent is p=.8889686876 plus ln(1.00016)/ln(2^40/3)≈.00000601. C=700 satisfies the strict survival threshold, so ≤1300 log2 X ordinary time is sufficient for all large X. This second numerical consequence is conditional on that bank's full finite residue replay; the scalar comparison alone is not a verification of its millions of coordinates.

```js
let n=100000n,h=158496n;
if(3n**n<=2n**h)throw Error("log lower");
for(const [a,b,s,q,L,D] of [
 [550n,1000n,38775n,100000n,100015n,100000n],
 [27n,50n,37664n,100000n,100016n,100000n]
]){
 if((s*D)**n*b**h<=(q*L)**n*a**h)throw Error("strict branching");
}
```

Because log2 3>h/n and z=a/b<1, these inequalities prove σ/λ>z^(log2 3). For explicit C, use ln(1+x)≥x−x²/2, p>.862 for the first bank and p>.8889 for the second (both elementary rational-power comparisons). Thus C ln λ>1−p in each case. The actual margin-induced exponent increment for the first bank is >.0000056 (use ln A<40 ln2<28). The lower count constants are not optimized.

## 4. Archive connections and limits

* [September value-time poset and excursion forest](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_posets_dags_20260927_spine_descent_tree.md) separates actual positive integer trees from formal coefficient words. This theorem uses literal endpoint distinctness to bound survival, not an unverified infinite-spine exclusion.
* [Finite tilted pressure/resolvent](https://github.com/eliottcassidy2000/math/commit/7d481bd3ffc470fadca14e0ec63a89ba356410e6) controls different weighted physical sums from above; it does not supply the present probability normalization.
* [Finite min-lift Haar deficit](https://github.com/eliottcassidy2000/math/commit/7736182443451f6e951cca81a3590902935bd05c) concerns worst residue pressure. Strict branching at a tilt above one half is compatible with its finite gap at the critical point.
* Classical primary benchmark: [Krasikov–Lagarias](https://arxiv.org/abs/math/0205002). No best-known lower-exponent or time-constant claim is made.

This closes a quantitative time/height/endpoint-shell conversion for strict subsolutions. It does not yield density one, uniform forward descent, or a proof of ordinary Collatz.
