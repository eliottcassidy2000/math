# A fixed right tape realizes the whole sign cube at an exact seed-span cost

The [delayed-carry example](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) used two left seeds and one common right driver. At depth three, a single common right tape and a single top residue vector already admit **all eight** left-edge itineraries on actual consecutive primes. More generally there is an exact minimum seed-span formula in the integer model, with an explicit optimal right tape. Prime occurrences at arbitrary depth below remain conditional.

## Exact fixed-driver criterion

Let the d nonnegative integer drivers be b₀,…,b_(d−1), and define F₀(x)=x, F_(i+1)(x)=|F_i(x)−b_i| on positive real x. A strict itinerary records every comparison sign, with zero forbidden. Each nonempty itinerary domain is an interval, and F_i has slope ±1 there. All 2^d itineraries occur on the positive real line **if and only if**
`b_j > Σ_(i>j) b_i for every j.`
For positive integer seeds, all strict words occur **if and only if**
`b_j ≥ 2+Σ_(i>j) b_i for every j.`

Indeed, once every partial itinerary has split at each step, every branch image has lower endpoint 0 (as a limiting value) and upper endpoint U, with one last unbounded branch. The next comparison at b splits each branch precisely when 0<b<U_min. The two children have upper endpoints b and U−b, allowing infinity. Thus U_min updates by min(b,U_min−b), giving after all steps min_j(b_j−Σ_(i>j)b_i). This proves the real test, since the terminal strict inequalities imply the corresponding inequalities for every prefix. Finite seed intervals have integer endpoints and lengths given by their final branch images; they contain a strict integer seed precisely when the length is at least 2. This gives the integer test.

## Minimum positive seed range with a shared residue

For an integer modulus M≥1, put K=max(2,M). When both the common seed residue and right tape can be chosen, the least possible largest seed realizing all 2^d words is exactly
`1+K(2^d−1).`
All distinct strict itinerary intervals are separated by integer breakpoints, so successive integer representatives are at least 2 apart. Sharing one class mod M also forces spacing at least M. To attain the combined bound take b_j=K·2^(d−1−j) and the seeds x_t=1+K t for 0≤t<2^d. The breakpoints are exactly K,2K,…,(2^d−1)K: they are multiples of K, the last one is the all-fall sum Σb_j, and there are 2^d−1 of them by full splitting. This proves the exact range. For M=1 the residue condition is vacuous and the optimum uses spacing two.

The drivers really arise from a common positive-integer **right half-gap tape**:
`g_i=K·2^(d−1−i)·3^i, 0≤i<d.`
All its forward differences are nonnegative. Its r-th left difference is K·2^(d−1−r), as follows either by the ordinary difference rule for a geometric progression of ratio 3/2, or by binomial inversion. Thus the right tape is an honest absolute-difference tape. Although there are 2^d distinct itineraries, the final apex for these equally spaced seeds is only 1 or K−1 (when K=2 both agree). This is a direct finite separation between complete comparison history and the terminal height.

## Eight real prime words at depth three

All lists in the replay are genuinely consecutive. They have the same entire top prime-label vector mod 6 (in fact the first label is 1 mod 6 and the other four are 5), the same right half-gaps (12,6,9) and hence drivers (12,6,3), and left seeds respectively 8,11,5,2,17,14,20,35 in lexicographic sign-word order, with fall encoded as bit 1. All eight sign words occur. Their final integer apices in that order are 1,2,2,1,2,1,1,14. This is not a claim about regularity of the wall starting at 2, or that the prime codebook attains the integer optimum in maximum seed.

Arbitrary depth can be realized on actual primes **conditional on Dickson** using the [gap forcing method of the delayed-carry proof](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md). Take K divisible by 2M and every prime ≤d+2. Keep base residue −1 modulo 2K for all templates. Each designated offset is 0 or 2 modulo 2K, so the designated prime positions all avoid 0 modulo the odd primes dividing 2K; they are all odd as well. For every undesired individual position inside a template choose a different covering prime larger than its full span, and place the starting value in the corresponding CRT class. No designated offset then vanishes mod its covering prime. Every remaining prime either exceeds the number of designated forms or was already treated. Dickson applies to each fixed admissible progression of translates, and produces the full codebook across these finitely many templates. This does not preserve the unconditional minimum in M once K is enlarged to clear the local prime constraints.

## Exact witness replay

```js
const rows=[[0,8,1,[1518481,1518497,1518521,1518533,1518551]],[1,11,2,[2824021,2824043,2824067,2824079,2824097]],[2,5,2,[1839283,1839293,1839317,1839329,1839347]],[3,2,1,[282769,282773,282797,282809,282827]],[4,17,2,[8101183,8101217,8101241,8101253,8101271]],[5,14,1,[622249,622277,622301,622313,622331]],[6,20,1,[1060993,1061033,1061057,1061069,1061087]],[7,35,14,[8865613,8865683,8865707,8865719,8865737]]];
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
for(const [code,seed,apex,p] of rows){
 const q=[];for(let i=p[0];i<=p.at(-1);i++)if(prime(i))q.push(i);
 const h=p.slice(1).map((u,i)=>(u-p[i])/2);
 if(String(q)!==String(p)||p.some((x,i)=>x%6!==(i?5:1))||h[0]!==seed||String(h.slice(1))!=="12,6,9")throw Error("prime chart");
 let a=seed,k=0;for(let b of [12,6,3]){if(a===b)throw Error("zero");k=2*k+Number(a>b);a=Math.abs(a-b);}
 if(k!==code||a!==apex)throw Error("itinerary");
}
if(rows.map(x=>x[0]).join()!=="0,1,2,3,4,5,6,7")throw Error("codebook");
```
