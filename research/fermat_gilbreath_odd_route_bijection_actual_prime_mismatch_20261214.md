# Odd-wall route code, and why a Lucas contributor need not be its origin

**Exact results for parity tapes, actual consecutive-prime replay, and a limitation of parity-only certificates. Not a proof or counterexample to Gilbreath.**

Use [Euler's sibling code](https://github.com/eliottcassidy2000/abstract-structures/blob/3a41075f89f59961075d9dab0c16797de1778431/cards/marked-ray-escape/gilbreath-path-triangular-sibling-code.md), [Weil's twin-prime barrier](https://github.com/eliottcassidy2000/math/blob/028b76f47f0a7de9a046d45a4e9aba3e73274303/research/weil_gilbreath_parity_only_wall_certificate_would_imply_twin_primes_20261214.md), [Gauss's terminal-band theorem](https://github.com/eliottcassidy2000/math/blob/4e047362f90036806e000a3fa88504d27cde4519/research/gilbreath_fixed_terminal_band_all_path_budgets_diverge_20261214.md) and [the finite-origin parity cutoff](https://github.com/eliottcassidy2000/math/blob/b0c89b2851ff8efa5c1b9e45a1d2ba8a43b976e6/research/fermat_gilbreath_fixed_origins_permanent_parity_excision_20261214.md). New here are the odd-apex global route law, the provenance-vs-Lucas test on real primes, and the bounded positive lift of the whole actual parity tape.

## An odd apex names one route; the route names the whole tape

Let the depth be d and the binary top row have d+1 entries. Work over F2 with adjacent XOR. From an odd cell exactly one parent is odd and the other is even; therefore there is exactly one backward path with every skipped sibling even. Its terminal bit is 1. Conversely, for every path of d L/R decisions there exists exactly one binary top row with odd apex and all its skipped siblings even.

One proof of the inverse uses the coefficient polynomial of a cell on interval [a,b], namely X^a(1+X)^(b−a). The d sibling reads have respective orders of vanishing d−1,...,0 at X=1. The apex read adds order d. Their orders are distinct, giving a basis in polynomials of degree <=d. This is the alternative valuation proof of Euler's invertible named-path code, with the apex in place of the terminal bit (the two differ by the sum of the skipped bits). Thus the 2^d odd rows and 2^d named routes are in bijection. Exactly binom(d,j) of those rows end at top index j. A fair tape conditioned on odd apex accordingly gives a binomial endpoint distribution, **not** an assertion that the primes have independent or fair residue labels.

For growing prefixes of one fixed tape, the odd-route origins are nondecreasing when restricted to odd apex times. At the depth of an earlier odd apex, a later route lies weakly to its right. If the two backward paths ever meet they coalesce by uniqueness; otherwise on each shallower row their ordered positions cannot cross (each left coordinate changes by 0 or 1). Consequently an origin occupies just one block in the list of odd-apex times, possibly missing. The old-prefix and fixed-terminal-band expiration theorems force the margin on both ends to diverge along this odd-apex subsequence of the actual primes. In particular, the zero-charge path cannot be eliminated by *fixed* end bands: it keeps moving in the middle.

## Actual-prime diagnostic: path provenance is not a Lucas summand

At depth d, the apex linear form uses only top positions that are binary submasks of d. Its unique zero-charge path may nevertheless end at an index with coefficient *zero* in that apex form. Example: consecutive odd primes 3,5,7,11 give half-gaps (1,1,2). Their parity triangle starts with (1,1,0), and the odd path from depth 2 chooses the right interval then its left endpoint, index 1; index 1 is not a submask of 2. The integer larger-parent path instead ends at index 2. Exact cancellation of linear coefficients does not track a named comparison route.

Replay over 16,384 prime-gap prefixes, ending at 180,533: 8,177 odd apices. In 8,126 of those, the path's zero-toll index is outside the Lucas support; in only 1,132 is it also the larger-integer-parent origin. The parity route used 135 distinct origins, in monotone order. The phrase “only 1,132” does not mean that the other paths incorrectly predict parity; they predict a different provenance mark. Enumeration of all 8,191 odd tapes through depth 12 verifies every route is used exactly once and the endpoint histogram is binomial; the basis argument proves all depths.

## Exact information obstruction

Take the *entire actual* prime half-gap parity tape b_j and lift it to 2+b_j or 2+3b_j. Both tapes are positive and bounded. In every positive-depth row, adjacent subtraction is exactly the corresponding binary XOR row respectively multiplied by 1 and 3 (the constant offset drops on the first row). Thus the first lift is always binary at positive depth; the second takes height 3 at every odd apex, infinitely often by Shiu and the invertible Pascal argument in the finite-origin cutoff. They have the very same parity at every cell, the same comparisons including ties, and even the same dominant routes at positive cells. This is a fixed-palette surrogate, not an alternative prime sequence.

More generally for any M, multiplying an actual integer half-gap tape by M+1 preserves every cell residue mod M and all fold comparisons, and multiplies every positive height by M+1. The corresponding rescaled odd positions keep the original prime positions modulo M; they are not asserted prime. Thus any proof that reconstructs the wall bound solely from those observations must add information distinguishing positive multiples of the modulus from zero, or an arithmetic size restriction that excludes the lift. This is complementary to Weil's twin-prime implication, which keeps the actual *integer* top heights while dropping non-parity tolls.

### Prime replay

```js
function audit(n=16384,L=200000){
const s=new Uint8Array(L+1),p=[];
for(let i=2;i*i<=L;i++)if(!s[i])for(let j=i*i;j<=L;j+=i)s[j]=1;
for(let i=3;i<=L&&p.length<=n;i+=2)if(!s[i])p.push(i);
if(p.length!==n+1)throw "sieve too short";
const g=Int32Array.from(p.slice(1),(x,i)=>(x-p[i])/2),O=Int32Array.from(g,(x,i)=>i),P=O.slice();
let odd=0,agree=0,notLucas=0,first=null,largestJump=0,prev=-1,seen=0,within32=0;
for(let d=0;d<n;d++){
 if(g[0]&1){odd++;const j=P[0];if(j<prev)throw "crossed";if(j>prev){seen++;if(prev>=0)largestJump=Math.max(largestJump,j-prev);}prev=j;
 if(j===O[0])agree++;if((j&d)!==j){notLucas++;if(!first)first=[d,p[d+1],j,p[j],p[j+1],O[0]];}if(Math.min(j,d-j)<32)within32++;
 }
 for(let a=0;a<n-d-1;a++){
   const x=g[a],y=g[a+1];if(y>x)O[a]=O[a+1];if((x&1)===0&&(y&1)===1)P[a]=P[a+1];g[a]=Math.abs(y-x);
 }
}
return {n,last:p[n],odd,agree,notLucas,first,largestJump,seen,within32};
}
console.log(audit());
```

## What the zero-bit route actually pays

On every positive-depth odd route in a positive input tape, the *last* skipped sibling is a positive even top entry. So parity zero never means cost zero in this setting. Of the 8,177 odd wall entries in the replay above, 8,176 are at positive depth. Of these, 8,170 also pay a positive even sibling higher up, and 2,240 still admit residual above 1 if we charge only the final sibling at its exact height. The largest additional even bill is 124.

There is a second consistency check. If a parity path takes a smaller integer parent at cells of heights summing to W, and its exact sibling bill is T, then g_j−T=h(0,d)−2W. This follows by telescoping the signed difference at every step. The replay checked it at every odd apex; 8,089 routes made at least one smaller-parent choice. This distinguishes a valid parity route from an integer explanation of the wall. It also shows why simply adding the compulsory positive first-row contact to a parity certificate still leaves unresolved routes.

```js
function audit(n=16384,L=200000){
const s=new Uint8Array(L+1),p=[];
for(let i=2;i*i<=L;i++)if(!s[i])for(let j=i*i;j<=L;j+=i)s[j]=1;
for(let i=3;i<=L&&p.length<=n;i+=2)if(!s[i])p.push(i);
if(p.length!==n+1)throw "sieve too short";
const g=Int32Array.from(p.slice(1),(x,i)=>(x-p[i])/2),O=Int32Array.from(g,(x,i)=>i),P=O.slice(),T=new Int32Array(n),W=T.slice(),F=T.slice(),base=g.slice();
let odd=0,agree=0,notLucas=0,first=null,largestJump=0,prev=-1,seen=0,within32=0,hotSeed=0,hiddenEven=0,hotAndHidden=0,wrong=0,largest=0,extraEven=0,extraAboveOne=0,maxExtra=0;
for(let d=0;d<n;d++){
 if(g[0]&1){odd++;const j=P[0];if(j<prev)throw "crossed";if(j>prev){seen++;if(prev>=0)largestJump=Math.max(largestJump,j-prev);}prev=j;
 if(base[j]>=3)hotSeed++;if(T[0]>0)hiddenEven++;if(T[0]>F[0])extraEven++;if(base[j]-F[0]>1)extraAboveOne++;maxExtra=Math.max(maxExtra,T[0]-F[0]);if(base[j]>=3&&T[0]>0)hotAndHidden++;if(W[0]>0)wrong++;largest=Math.max(largest,T[0]);if(base[j]-T[0]!==g[0]-2*W[0])throw 'cost identity';if(j===O[0])agree++;if((j&d)!==j){notLucas++;if(!first)first=[d,p[d+1],j,p[j],p[j+1],O[0]];}if(Math.min(j,d-j)<32)within32++;
 }
 for(let a=0;a<n-d-1;a++){
   const x=g[a],y=g[a+1];if(y>x)O[a]=O[a+1];if((x&1)===(y&1)){}else if(y&1){P[a]=P[a+1];T[a]=T[a+1]+x;W[a]=W[a+1]+Math.max(0,x-y);F[a]=d===0?x:F[a+1];}else{T[a]+=y;W[a]+=Math.max(0,y-x);if(d===0)F[a]=y;}g[a]=Math.abs(y-x);
 }
}
return {n,last:p[n],odd,agree,notLucas,first,largestJump,seen,within32,hotSeed,hiddenEven,hotAndHidden,wrong,largest,extraEven,extraAboveOne,maxExtra};
}
console.log(audit());
```
