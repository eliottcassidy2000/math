# Rule 90 live-cell strip: radius is less concentrated at every positive moment order

Use the limiting time and radius measures of the [Rule 90 joint strip law](https://github.com/eliottcassidy2000/math/blob/1ca2243fa23e938a17edb4fc6492ef34c075ba17/research/rule90-dyadic-shell-joint-time-radius-measure.md). Their exact collision dimensions (moment order 2) differ. This separation holds at every q>0, including the entropy rate at q=1 and the heaviest-cell exponent q=infinity.

At every finite dyadic depth, the sorted time mass vector majorizes the sorted radius mass vector: every collection of the same number of the heaviest cells has at least as much total mass in time. Also, the radius-time separation in Rényi entropy grows at least linearly in the depth for each fixed q>0.

## Two refinement arguments

Drop the common normalization 3^n temporarily. The time tree replaces a weight s by (2s,s). Radius cells carry Stern pairs (a,b), with s=a+b; their child weights are (2a+b,a+2b), both between s and 2s. The time refinement applied to any two previously majorized parent mass vectors preserves majorization (tensor the doubly stochastic matrix with the identity in the two child types). Each radius child pair is a doubly stochastic mixture of (2s,s), so induction gives the stated finite majorization.

One step can be tight if a=0 or b=0. Two steps give a uniform strict gap. Let x=a/s. The four radius grandchild weights divided by s are

    1+2x, 2+x, 3−x, 3−2x.

The sum of their q-th powers is convex in x for q>1 and symmetric, so its maximum is the endpoint value R_q=1+2^q+2*3^q. For 0<q<1 it is concave and the same endpoint gives the minimum. The time counterpart T_q=(1+2^q)^2 obeys T_q>R_q for q>1 and T_q<R_q for 0<q<1, by strict midpoint convexity or concavity at 2,3,4. Thus with base-two logs the per-level Rényi entropy gap has lower bound

    log₂(T_q/R_q)/(2(q−1))       q>1,
    log₂(R_q/T_q)/(2(1−q))       0<q<1.

Odd depths add at least the corresponding one-step entropy ordering. For Shannon entropy, normalized conditional grandchildren are divided by nine. Their entropy is concave in x, so it is minimized by (1,2,3,3)/9, strictly above the two-step time entropy of (1,2,2,4)/9. The chain rule gives at least half that difference per level.

For finite q≠1 the individual radius rates exist: after n digits a subtree starts from a normalized pair (x,1−x). Each terminal mass is the same convex combination of the two endpoint terminal masses. Reflection makes the endpoint partition sums equal. For q>1 convexity bounds the subtree factor above by that endpoint sum, and the trivial power inequality bounds it below by 2^(−q) times the endpoint sum. For 0<q<1 the inequalities reverse, with the upper bound twice the endpoint sum. In particular the logarithms are subadditive or superadditive, respectively, and bounded linearly, so the rates exist. These arguments use positive moment orders only.

At q=infinity, the largest unnormalized radius mass at depth n is F_(n+2), where F_0=0 and F_1=1. Sort each Stern pair: the componentwise maximum with a fixed starting pair is obtained by retaining the larger component beside the sum at each step. Starting from (0,1) gives the Fibonacci consecutive pair, so the exact maximum mass is F_(n+2)/3^n. The time maximum is (2/3)^n. Their heaviest-cell exponents are log₂(3/φ) for radius and log₂(3/2) for time, with φ the golden ratio.

## Verification

~~~js
let pairs=[[0,1]],a=1,b=1;
const pop=x=>x.toString(2).replaceAll("0","").length;
for(let n=0;n<=15;n++){
 const R=pairs.map(([a,b])=>a+b).sort((a,b)=>b-a);
 const T=Array.from({length:2**n},(_,j)=>2**(n-pop(j))).sort((a,b)=>b-a);
 if(R[0]!==b)throw Error("Fibonacci "+n);
 let d=0;
 for(let j=0;j<R.length;j++){d+=T[j]-R[j];if(d<0)throw Error("majorization "+n+"/"+j);}
 if(d)throw Error("normalization");
 pairs=pairs.flatMap(([a,b])=>[[a,a+b],[a+b,b]]);
 [a,b]=[b,a+b];
}
~~~

This is concentration of two geometric projections of one public additive pattern, not a statement about stationary Rule 30 or primes.
