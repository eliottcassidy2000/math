# A spectral saving in the integer lifts of tall shallow Gilbreath rows

**PROVED.** Counts actual consecutive-prime starts in a marked large-amplitude regime. The unmarked shallow-row theorem is a separate corollary. Neither excludes exceptional starts.

Let L=log X, l=log L, j=floor(L^θ), 0<θ<1 fixed. Start a consecutive prime window in [X,2X] with j+s full gaps and let H be their actual maximum. Take s≥1 of order at most l, and form the length-j row by applying D, successive absolute differences, s times. Suppose the row lies in {0,d}, with at least ηj entries equal to d, and d≥δH, for fixed 0<η,δ≤1. Set

    c_δ = −log cos(π/(floor(1/δ)+2)),
    A = (1−θ)l − log l − (s+1)log 2 + η c_δ H_s,

where H_s=sum_(u=1)^s 1/u is harmonic (not a height). Uniformly when A→∞ the number of starts is

    O_{θ,η,δ}(X exp(−j A/(8(s+2)))).

Thus, for each fixed ε>0, the depth ceiling in this count is

    s ≤ ((1−θ)l − (1−η c_δ + ε) log l)/log 2.

For a dense row of jumps exceeding half the raw maximum, the second-order loss is at most (1−η log 2 + ε) log l, rather than the 2 log l in the [original moving depth–alphabet bound](https://github.com/eliottcassidy2000/math/blob/5ca5c0d1e7bfcbfec8d0aa95c64d3915341622eb/research/hardy_gilbreath_shallow_prime_rows_depth_alphabet_slack.md). Of that improvement, one log l comes from using a product-truncated square, independent of the height mark. The harmonic term is the genuine extra saving for large steps.

## The inverse step is a union of path graphs

For a prescribed inverse increment a>0, use the adjacency matrix T_a on {0,…,H} with T_a(x,y)=1 exactly when |x−y|=a; let T_0=I. The components for a>0 are paths along residues mod a. The path on t vertices has operator norm 2 cos(π/(t+1)): its sine eigenvectors sin(π i b/(t+1)), 1≤b≤t, give eigenvalues 2 cos(π b/(t+1)). Thus the norm of T_a is exactly 2 cos(π/(floor(H/a)+2)). In particular a≥δH costs at most 2 exp(−c_δ), and if a>H/2 it costs exactly 1. This last case is a partial involution: once the present height is named, no sign bit is needed. A zero also costs one, not two.

Given a whole comparison row a_1,…,a_v, its number of predecessor rows inside [0,H] equals 1^T T_(a_1)…T_(a_v) 1. It is at most (H+1) times the product of the norms. The matrices need not commute. Keeping each increment and the common height cap is essential: the same binary parity word can describe tiny steps with branching or steps whose inverse is forced. The [integer-lift wheel calculation](https://github.com/eliottcassidy2000/math/blob/58b3d88ee0f434a3c65200add9c9b65265db310c/research/gilbreath_integer_height_wheel_exact_cold_runs_20261214.md) likewise distinguished finite integer confinement from recurrence on a residue quotient; the [graded Collatz transfer](https://github.com/eliottcassidy2000/math/blob/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6/01-canon/theorems/THM-4631-level-factorisation-of-the-compressed-twisted-transfer-operator-of-the-px-plus-1-maps-fast-modes-are-the-doubling-cycles-on-the-units-mod-p-i.md) motivates breaking a transfer into exact small graph components rather than pricing all outgoing choices uniformly.

## A marked cone pays the saving back through every layer

If an entry in row s is at least d, its ancestor interval at row t contains an entry at least d: absolute differencing nonnegative entries cannot exceed their maximum. A single index in row t belongs to at most s−t+1 such intervals. Thus row t has at least ηj/(s−t+1) large steps, for 1≤t≤s. Summing these forced large-step counts over all inverse layers gives at least ηj H_s, with no assumption of disjoint ancestor cones. Multiplying the matrix bounds gives at most

    (H+1)^s 2^(sj+s(s−1)/2) exp(−c_δ ηj H_s)

possible raw rows for a fixed terminal word and actual marked H. This does not assert that every intermediate inverse can be signed independently; using products of upper counts is sufficient. As a control, in the two-height one-step alphabet with d>H/2, each admissible initial height forces the entire inverse for a fixed zero/jump pattern. In contrast when H/d tends to infinity, the norm tends to 2, so no such uniform constant saving may be assigned to a small terminal d.

## Actual prime count using a product-truncated square

Discard windows having any raw gap exceeding G=exp(j A/(4(s+2))). This costs O(k(X/G+1)) for k=j+s+1 labels: each huge consecutive-prime interval can contaminate at most k windows and these huge intervals are disjoint, with at most one crossing the right endpoint. Windows extending past the right endpoint start among the last k primes in the dyadic interval. For all remaining windows, charge two integer marks H,d≤G and at most 2^j terminal words. The log menu including the inverse bound is at most

    (s+2)log(G+1) + j[(s+1)log 2 − η c_δ H_s]+O(s²)
    = j[(1−θ)l − log l − 3A/4]+o(j).

For each raw word, its k distinct label offsets span at most kG. Take z=L^4, y=exp(L/(8k)), and divisor cutoff R=X^(1/4) in [Parmenides' centered Selberg square](https://github.com/eliottcassidy2000/abstract-structures/blob/a1e0d00c2a14ad3d5cc47de638573f044063856d/abstract-concepts/gilbreath-selberg-square-full-near-log-prime-cold-tail.md). Here are the parameter checks. If g_p=ν_p/p is the forbidden fraction, the truncated divisor weight H_R retains a positive fraction of the full product weight: the expectation of the log of the auxiliary divisor is at most k sum_(z<p≤y) log p/p = L/8+o(L), below log R=L/4. The square error is R² exp(O(k l)), since the Rankin product bound still has log O(k sum 1/p)=O(kl), even for this growing y. The aggregate error over our exp(O(kl)) tuples is X^(1/2+o(1)). The collision loss is o(1) because the log of the pair-difference product is O(j³l) and z=L^4. Mertens gives

    log H_R ≥ k[(1−θ)l−log l+O(1)],

since log log y=(1−θ)l+O(1) and log log z=log l+log 4. Then the surviving main terms contribute O(X exp(−j A/2)) for large X. The separate large-gap term gives the displayed bound (k and any O(l) depth-union factor are absorbed). For the stated depth ceiling, near its upper edge H_s=log l+O(1) and A≥ε log l−O(1); at smaller s the slack remains at least that large since c_δ≤log 2 and A decreases as s grows.

**Unmarked variant.** Omit the harmonic term and use the usual q^j (G+1)^(s+q) menu for an unknown terminal alphabet of at most q values. For q≤√j and slack A_0=(1−θ)l−log l−s log 2−log q tending to infinity, the same parameters and G=exp(j A_0/(4(s+q))) give O(X exp(−j A_0/(8(s+q)))). This saves one log l even without a height ratio. The marked saving does not extend to arbitrary d/H→0, and neither estimate reaches the much deeper or pointwise exclusions in [Chase–Hunter–Tao, Theorem 1.6](https://arxiv.org/html/2607.08712v1).

## Independent finite checks of the two transfer steps

Enumerate all 61,775 five-entry inputs with marked caps 1 through 7. The integer cone inequality passed on 1,288,768 marked cone instances; 1,115 comparison words using only zero steps or steps above half the cap passed the integer forced-walk bound. A separate numerical smoke check of the cosine product passed on all 7,845 observed comparison profiles. The exact spectral statement follows from the sine diagonalization above, not floating point.
```js
function check() {
 let rows=0, coneChecks=0, pathChecks=0, involutions=0,maxFactor=0;
 const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 for(let H=1;H<=7;H++){
   const len=5, tab=new Map();
   for(let word=0;word<(H+1)**len;word++){
     let x=word,A=[];for(let i=0;i<len;i++){A.push(x%(H+1));x=Math.floor(x/(H+1));} rows++;
     const levels=[A];for(let s=1;s<len;s++)levels.push(D(levels.at(-1)));
     const key=levels[1].join(",");tab.set(key,(tab.get(key)??0)+1);
     for(let s=1;s<len;s++) for(let h=1;h<=H;h++){
       const m=levels[s].filter(a=>a>=h).length; if(!m)continue;
       for(let t=1;t<=s;t++){
         const q=levels[t].filter(a=>a>=h).length;
         if(q*(s-t+1)<m)throw Error("bad cone");
         coneChecks++;
       }
     }
   }
   for(const [key,c] of tab){
     const a=key.split(",").map(Number);
     if(a.reduce((z,y)=>y?z*(2*Math.cos(Math.PI/(Math.floor(H/y)+2))):z,H+1)+1e-7<c)throw Error("matrix product bound");
     if(a.every(y=>y===0||2*y>H)){if(c>H+1)throw Error("large forced walk");involutions++;}
     pathChecks++;
   }
 }
 return {rows,coneChecks,pathChecks,involutions};
}
console.log(check());
```
