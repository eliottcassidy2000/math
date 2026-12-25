# A disjoint ternary first-descent sieve lowers the latest Collatz profile bound below 1.078%

**PROVED (finite exact certificate and an affine induction reduction):** the first slope-contracting odd inverse words of depth at most 20 supply a union of ternary congruence classes with exact density 1630863177/3486784401 = .467726991245... over integers. Every positive odd n≥11 in that union has an actual smaller positive odd seed whose orbit reaches n. Intersecting this universal ternary gate by CRT with the current dyadic 35-class compiler and existing second-seam predicate improves the rigorous upper bound for undispatched least-positive-counterexample profiles to **0.010776724049844979 < 1.078% of odd starts**.

This is a conditional minimal-counterexample restriction, NOT a theorem stating convergence of a corresponding density or a proof that any remaining profile contains a divergent orbit.

## 1. Exact first slope-drop inverse words

For odd positive y put I_e(y)=(2^e y−1)/3, e≥1, when integral and positive. Then T^e I_e(y)=y for the ordinary shortcut. For a sequence e_1,...,e_d of inverse exponents, let E_i=Σ_(j≤i)e_j and B_i=2^(e_i)B_(i−1)+3^(i−1), B_0=0. Its composite is

    I_(e_d)∘...∘I_(e_1)(n)=(2^E_d n−B_d)/3^d.

Integrality at the final stage implies integrality of every earlier stage: reduce the last numerator modulo 3^(d−1) and invert 2^(e_d), then induct. All inverse outputs are odd, because the numerator at each stage is odd and the denominator3 odd. Positivity of the last output implies positivity of earlier sites by the actual forward maps. Thus this is not a formal congruence without a physical path.

Require 2^E_i≥3^i for every i<d and 2^E_d<3^d. This is the *first slope contraction*, and the associated cylinder is exactly

    n≡B_d (2^E_d)^(-1) mod 3^d.

Write A_i=2^E_i/3^i. The final slope A_d is strictly less than one and at least 2/3 (previous slope ≥1, final exponent at least1). The affine subtraction constant is

    B_d/3^d = (1/3) Σ_(i=1..d) A_d/A_i ≤ d/3,

since all earlier A_i≥1 and the last ratio is1. Accordingly the preimage is at least (2n−d)/3>0 for n≥11,d≤20, and is strictly less than n. The actual smaller positive preimage suffices to exclude the least counterexample. The finite n<11 all converge by direct iteration; there is no small-number exception needed in that application.

## 2. Exhaustive ternary union, compressed by first-hit cylinders

For a depth cap D, let Emax be the largest integer with 2^Emax<3^D. A prefix at depth i can still reach a slope contraction at some depth ≤D only if E_i+(D−i)≤Emax: append the minimal exponent-one choices after its first contraction, which retains contraction up through D. Conversely this is only a pruning criterion; the actual terminal slope test is still performed.

Enumerate the finite words meeting the budget, stop at the first slope contraction, and mark their cylinder residue with depth d. A cylinder at depth d is contained in a marked earlier cylinder of depth j exactly when their residues agree modulo 3^j. Deduplicate and discard such descendants. This assigns disjoint physical ternary cylinders, not a count of words or an independence heuristic.

The exact raw first-contraction word counts and minimal surviving cylinder counts through D=20 are:

|d|words|new disjoint cylinders|
|---:|---:|---:|
|1|1|1|
|2|1|1|
|4|2|1|
|6|7|2|
|7|30|8|
|9|113|28|
|11|525|124|
|12|2652|602|
|14|11433|2498|
|16|58040|12319|
|18|312455|64759|
|19|1741350|353912|

All omitted depths through 20 give zero new cylinders. Hence the union density is d20=Σ count(d)/3^d = 1630863177/3486784401. It includes the old n≡2 mod3 gate and the n≡4 mod9 gate: those arise at depths 1 and2 respectively. Conditional on n not≡2 mod3, the further removed fraction is (d20−1/3)/(2/3)=.2015904868676..., rather than only one sixth from the depth-two gate.

## 3. Exact CRT intersection with the physical 35-class ledger

Use the [latest disjoint 35-class compiler bound](https://github.com/eliottcassidy2000/each-problem/commit/18112f7399e83d27e3c26f9044f63f5335302afb),

    B=1656108602778000320005020747579445 /
      124615124604835863084731911901282304.

Other than the separately refined (m,v)=(3,2) class its retained terms are dyadic cylinders or limits of dyadic valuation gates, intersected only with q≠0 mod3. For n=2^(m+1)q−1 this is exactly n≠2 mod3 (independent of m). By CRT each retained dyadic cylinder has the same relative new ternary complement measure, f=(1−d20)/(2/3). The same holds for the countable second-seam refinement by its convergent tail. This is exact congruence intersection, not correlation assumptions about ordinary trajectories. The tail bounds are proportional too since the untested tail only retains the same q filter.

For the separately counted (3,2) term, [the earlier refinement](https://github.com/eliottcassidy2000/each-problem/commit/b79c771f720a1931a0e6bcb59093c32e01f898ee) already used q=2 mod9, equivalently n=4 mod9. The retained ternary mass there was 5/9 instead of2/3; use factor g=(1−d20)/(5/9) instead. Its contribution to B is

    R=(1004790/8388608)·(1/96)·(5/6).

Thus the improved bound is (B−R)f+Rg, exactly

    130070890066690809707687083426492468349215 /
    12069613127800360460255971435674927485681664
    = .010776724049844979...

This strictly improves the existing 1.329% local profile bound to <1.078% without increasing any dyadic clock. The ternary depth filter covers every qualifying ordinary n, so these removed terms are disjoint from previously accepted dyadic certificates by construction.

## Replay (exact integers; no full 3^20 array)

```js
function sieve(D){
let P=Array.from({length:D+1},(_,d)=>3**d),Emax=0;
while(2**(Emax+1)<P[D])Emax++;
let sets=Array.from({length:D+1},()=>new Set),raw=Array(D+1).fill(0),hist=Array(D+1).fill(0),cache=new Map;
const mod=(x,m)=>((x%m)+m)%m;
function inv(a,m){let t=0,u=1,b=m;a=mod(a,m);while(a){let q=Math.floor(b/a);[t,u]=[u,t-q*u];[b,a]=[a,b-q*a]}if(b!==1)throw Error("not a unit");return mod(t,m)}
function rec(d,E,B){
 if(d>=D)return;
 let dd=d+1,max=Emax-(D-dd);
 for(let e=1;E+e<=max;e++){
  let EE=E+e,U=2**EE,V=2**e*B+P[d];
  if(U<P[dd]){
   raw[dd]++;let key=dd+","+EE;
   if(!cache.has(key))cache.set(key,inv(U,P[dd]));
   let x=Number((BigInt(V%P[dd])*BigInt(cache.get(key)))%BigInt(P[dd]));
   let cov=false;for(let j=1;j<dd;j++)if(sets[j].has(x%P[j])){cov=true;break}
   if(!cov)sets[dd].add(x);
  }else rec(dd,EE,V);
 }
}
rec(0,0,0);
for(let d=1;d<=D;d++)for(let x of sets[d]){
 let cov=false;for(let j=1;j<d;j++)if(sets[j].has(x%P[j])){cov=true;break}
 if(!cov)hist[d]++;
}
let num=hist.reduce((s,v,d)=>s+v*P[D-d],0);return {D,hist,raw,num,den:P[D]};
}
const z=sieve(20);if(z.num!==1630863177||z.den!==3486784401)throw Error(JSON.stringify(z));console.log(z);
```

At D=20, Emax=31; for any explored prefix B/U=Σ 3^(i−1)/2^E_i≤(D−1)/3+1/2 so B remains safely below 2^35. Powers of 2 and3, modular Euclid intermediates, and count arithmetic fit exactly in JavaScript Number's integer range; the one potentially larger modular multiplication is BigInt. The pruning proof does not rely on numeric logarithms; the replay uses integer power comparisons.

Archive lenses: [branch-toll rank](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/collatz_branch_toll_rank_20261004.md) retains actual inverse exponent tolls; [first-drop window](https://github.com/eliottcassidy2000/math/commit/66c9e21c09050c608929d23b2bd96c76585e9bbf) distinguishes first symbolic crossings from endpoint counts; [CRT coupled sections](https://github.com/eliottcassidy2000/each-problem/commit/9d30ed4dbb49a5decd23aca9641d97956e64c5df) retains exact compatibility. Compare [Lagrange's two-gate rail sieve](https://github.com/eliottcassidy2000/math/commit/9beac1b65ca8054e628073c904c0c842017e9b46), which uses exact mixed rays; this universal first inverse gate applies to all reserve classes at once. The next question is a joint dyadic-conditioned forward/ternary-reverse tree beyond the independent gate, not a claim that the remaining bound vanishes.


## 4. Use the first two actual odd shortcuts before the reverse first crossing

All residual dyadic classes in the current ledger have n=2^(m+1)q−1 with m≥1. Thus the first two shortcuts both use the odd rule. For j=0,1,2, their actual endpoint is

    y=T^j(n)=3^j(n+1)/2^j−1.

Now require the first reverse slope strictly below (2/3)^j, instead of below one. With the same inverse notation, the crossing condition is 2^(E_d−j)<3^(d−j), never possible for d≤j. Put k=d−j and limit k≤D. The smaller candidate is

    w = A(n+1)−b',
    A=2^(E_d−j)/3^(d−j) in [2/3,1),
    b'=(2^E_d+B_d)/3^d.

The bound A≥2/3 holds because the immediately preceding reverse prefix still has slope at least (2/3)^j. The affine inverse recursion for b' starts at 1 and sends b' to (2^e b'+1)/3, which is ≥1 whenever b'≥1 and e≥1. Also b'≤1+d/3 by the same suffix-slope argument as before. Hence w<n strictly, and w≥(2n−d−1)/3>0 for n≥13,d≤22. The finite odd n≤11 converge by literal iteration. Both paths really meet at y.

The exact integrality condition is 3^j | (2^E_d+B_d), followed by the single ternary cylinder

    n+1 ≡ [(2^E_d+B_d)/3^j] · (2^(E_d−j))^(-1) mod 3^(d−j).

As before final integrality implies the intermediate inverse steps are integral, and positivity at the final step ensures all are physical. Dyadic conditioning supplies the first j odd steps, while this residue test is entirely ternary. At any prefix i one may prune if 3^min(i,j) does not divide 2^E_i+B_i: subsequent recurrences multiply this quantity by powers of two and add multiples of 3^i, so the failure cannot be repaired.

**Exact joint bank.** Take D=20 and union j=0,1,2, retaining disjoint first-hit congruence cylinders as before. The counts of new disjoint cylinders by excess depth k=1,...,20 are

    [1,1,0,1,0,4,17,0,64,0,296,1485,0,6330,0,31857,0,170036,940700,0].

Thus the enlarged ternary density is 1677418116/3486784401=.48107881735358..., and the exact CRT combination in section3 with d20 replaced by that number becomes

    1014464968030827380007114845438624061071675 /
    96556905022402883682047771485399419885453312
    = .010506394833134449 < 1.051% of odd starts.

Every old filtered residue (including the separate (3,2) mod9 refinement) is treated with its correct ternary base mass. No assumption of independent orbit bits occurs. The two-step forward gate applies to all original m≥1 residual terms, including the coarse tail.

**Replay changes:** enumerate j=0,1,2 with total inverse depth at most D+j, total exponent budget Emax+j, and terminate at dd>j, 2^(EE−j)<3^(dd−j). At every prefix prune when (U+V) mod3^min(dd,j) is nonzero, where U=2^EE, V=2^e B+3^d as in the previous replay. At termination set k=dd−j, modulus=3^k, and x=(((U+V)/3^j)·inverse(2^(EE−j))−1) mod modulus. Use BigInt for the modular multiplication; deduplicate over all three j in the same prefix sets, then count undominated cylinders. The inverse prefix pruning and the final positivity/height guards are proved above, so the replay covers physical certificates, not just slope fractions.

At D=16, allowing j up to11 with the prefix divisibility prune gives only 314 additional cylinders at depth16-equivalent precision beyond j=2: the exact union rises from 20655132/43046721 to 20655446/43046721. Thus simply increasing the initial odd-run depth is not the main lever. A forward endpoint after an even step requires retaining its actual affine carry and dyadic residue; it is an attractive but different next test.
