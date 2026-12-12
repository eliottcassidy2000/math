# Gilbreath strip: exact Pascal covering radius at every width and time

**PROVED (finite strip with one arbitrary-height defect).** An exact two-distance recurrence computes the optimum open-loop binary drive for every width and time horizon. At dyadic **total width** there is a closed formula. This improves the controlled one-defect benchmark, not the integer contraction theorem for actual prime gaps or even the forcing time for arbitrary nonbinary strips.

This extends [Kaczynski's covering-radius reduction and special cases](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_gilbreath_pascal_covering_radius_control_20261212.md), and is complementary to [Cauchy's parallel drain with bounded zero runs](https://github.com/eliottcassidy2000/math/blob/558b8913caef49f59db45a31db870d4363f32727/05-knowledge/results/cauchy_gilbreath_forced_strip_parallel_maximum_drain_20261212.md). The two guarantees quantify different objects: we optimize the drive against all binary suffix seeds for one defect; the parallel theorem bounds all states under each sufficiently active drive.

## Strip and code

The width-F strip obeys x_i(t+1)=|x_i(t)−x_(i+1)(t)|, with a prescribed binary input at its right boundary. Initially x_0=M≥2 and the remaining k=F−1 sites are arbitrary bits, with F≥2. Until the leftmost value is binary, each driving 1 from the suffix subtracts one, and each 0 does nothing. Thus the problem is to ensure M−1 ones in this leftmost read of the binary suffix during T updates, simultaneously for all its k initial bits.

Define v_(T,j)(t)=1 iff j is a binary submask of t, for 0≤t<T. Let C(T,k) be the span of the first k such columns j=0,...,k−1. The binary suffix follows XOR, so its first-site reads for a fixed drive form a coset of C(T,k). Every coset is attainable: the external input at time s reaches that site at time s+k along its unique fastest path, and the first min(T,k) code coordinates can be prescribed arbitrarily by unit triangularity. Thus the right drive can produce all vectors whose first min(T,k) reads vanish with zero initial suffix, and those meet every coset. It follows that the least T is the first T with covering radius ρ(T,k)≥M−1.

## A two-distance recursion (proved)

For each target word w of length T, retain the pair
```
(a,b) = (dist(w,C(T,k)), dist(w,C(T,k)+v_(T,k))).
```
Let B(T,k) consist of the componentwise undominated attainable pairs. The radius is max a on B(T,k). When k≥T, B={(0,0)}, since C is full and v_(T,k)=0. When k=0<T, B={(i,T−i):0≤i≤T}. For the other cases put j=floor(k/2). Take (a,b) from B(ceil(T/2),j) and (c,d) from B(floor(T/2),j). Form the pair
```
k even: (a+c, b+d)
k odd:  (min(a+c,b+d), min(a+d,b+c)).
```
Prune componentwise dominated pairs and duplicates. The result is B(T,k).

**Proof.** Split observation times by their low bit. The even coefficient index 2i gives the same column at both shorter lengths; the odd index 2i+1 gives zero at even times and the corresponding column at odd times. For even k=2j the resulting code is the product of the two shorter codes: write the even/odd restricted codewords as (u,u+v), with independently chosen j-coefficient vectors for u,v. The next column translates both product factors to their marked cosets, giving the first formula. For odd k=2j+1 the code is the union of the products with equal next coefficient (zero in both factors, or one in both). Translation by its next column 2j+1 instead pairs opposite next coefficients. Add distances on each product, then minimize over its two choices. Any independently selected shorter words combine into one word by interleaving. All operations are nondecreasing in every distance, so pruning dominated pairs never hides a maximal result. Induct on T.

There are at most T+1 undominated pairs. Keeping the largest second coordinate for each first coordinate, then scanning first coordinates in decreasing order, prunes in O(T) time after the Cartesian product. At a fixed depth there are at most two subproblem lengths (one rounded up and one down), always with the same k obtained by repeated halving. With memoization, the resulting arithmetic operation count is O(T²). A realizing target word can be recovered by storing parents, translated into the coset representative with initial zero reads, and inverted through the fastest-path triangular drive map. In particular, no search through all 2^T drive words is needed.

## Closed form for dyadic total width (proved)

[Heraclitus independently obtained this dyadic-width specialization](https://github.com/eliottcassidy2000/math/commit/4570da512d20577edfa9ed2a2d76d339b25b451a) concurrently. The paired-distance recursion above covers non-dyadic widths as well.

Take F=P≥2 a power of two, so k=P−1, and write T=qP+s, 0≤s<P. Then
```
ρ(T,P−1) =
 (P−s) floor(q/2) + s floor((q+1)/2) + 1_{s=0 and q odd}.
```
All columns repeat modulo P. On a complete period, their span is precisely the even-weight words: every proper-submask column has even weight, and these P−1 independent columns fill the hyperplane. Thus codewords are specified by P repetition-lane bits with XOR zero. For a target with n_i sites in lane i, unconstrained nearest choices cost sum_i min(w_i,n_i−w_i), where w_i counts ones in that lane. If a tie is present we can choose even XOR at no additional cost. Otherwise if the majority choices have odd XOR, we must change one lane at cost min_i |n_i−2w_i|.

Write B=sum_i floor(n_i/2). If an even-length lane is tied, the constrained distance is ≤B. If some even-length lane is untied, let |n_i−2w_i|=2e>0 there. If any odd-length lane has imbalance 1, the extra cost is at most 1, already paid by the lost e in that even lane. Otherwise all odd-length lanes, if present, have imbalance at least 3. If there are at least two even-length lanes, the loss from two such lanes is at least twice the minimum half-imbalance among them, hence pays the correction. If there is exactly one even-length lane, at least one odd-length lane has imbalance 2f+1 with f≥1; total loss is at least e+f ≥ min(2e,2f+1) (if e≤f use 2e, and otherwise use 2f+1). This proves the bound B whenever any length is even, including empty lanes, and choosing each lane as balanced as possible attains at least B. If all lengths are odd, choosing imbalance 1 everywhere with odd XOR attains B+1. If the least imbalance is 1 the upper bound is immediate, and if it is 2f+1≥3 then at least 2f is lost overall (P≥2), again proving the upper bound B+1. All lengths are odd exactly at s=0 with odd q.

Inverting, write M−1=aP+b with 0≤b<P. The optimal one-defect forcing time is 2aP if b=0, (2a+1)P if b=1, and (2a+1)P+b if b≥2. The one-step exception at b=1 is an extra parity constraint, not a rise in driving density.

**Small separation.** At F=4, M=3 the optimal one-defect time is 6, and drive 010000 works. For the full [0,3]^4 initial box, exhaustive verification finds no drive of length 7 and finds drive 10001000 of length 8. So the codimension-one formula cannot be applied to a strip carrying several neighboring heights. This gives a concrete reason not to turn every tall prime defect into an independent one-defect pulse.

## Three archive draws

- [March tournament staircase decomposition](https://github.com/eliottcassidy2000/math/commit/ccec37f10f83a57e664b1c2067b16360631888fa) separates the shared interior from two boundary pieces and a distinguished apex. Here splitting the Pascal matrix leaves two shorter blocks with one possible shared coefficient, distinguished explicitly by its two cosets. The block matrix is not asserted to be a tournament adjacency matrix.
- [May Zeckendorf tournament pair automaton](https://github.com/eliottcassidy2000/math/commit/43da82d6228b9b51a80602c1f08fb6b9d03a5709) gave a useful precedent and guardrail: emitting pairs needs the actual free/constrained state and its correct initial value, rather than the count after merging states. Here a single radius for each child loses the equality/opposition choice; the two distances are the retained state.
- [October Pascal endpoint/prefix audit](https://github.com/eliottcassidy2000/math/commit/91e91f16be602d97f9cc8cdb306edcfc7055edd4) separates a terminal statistic from simultaneous trajectory safety. Here binary entry by a finite forcing time leaves possible earlier failures of the odd Gilbreath edge untouched; and the width-four hostile separates the one-defect lane from the full alphabet.

The same least-index-bit split is the binary Pascal counterpart of tracking the two modular wheel phases rather than merging them prematurely. It imposes no assumption about how real prime-gap residues drive the strip. [Prime annular support](https://github.com/eliottcassidy2000/math/commit/7423efa7834a4d16c5e5e8abf2d62e252cb0a165) gives unconditional unbounded support but not the distances to these code cosets at the needed heights and locations. An arithmetic bridge would have to bound the *actual* drive's distance to the code (or exclude multiple tall neighboring defects), not choose a favorable coset.

## Exact independent replay

The first loop compares the entire Pareto profile with direct codeword enumeration for 66 (T,k) pairs. The second tests 642 codimension-one formulas. A third tests 16 optimum one-defect forcing times directly with the integer update, plus the width-four full-box separation.

```js
const memo=new Map();
function fronts(T,k){
 const key=T+":"+k;
 if(memo.has(key))return memo.get(key);
 let o;
 if(k>=T)o=[[0,0]];
 else if(k===0)o=Array.from({length:T+1},(_,w)=>[T-w,w]);
 else{
  const p=Math.floor(k/2),best=Array(T+1).fill(-1);
  for(const [a,b] of fronts(Math.ceil(T/2),p))
   for(const [c,d] of fronts(Math.floor(T/2),p)){
    let u=k%2?Math.min(a+c,b+d):a+c;
    let v=k%2?Math.min(a+d,b+c):b+d;
    if(v>best[u])best[u]=v;
   }
  o=[];let max=-1;
  for(let u=T;u>=0;u--)if(best[u]>max){max=best[u];o.push([u,max]);}
 }
 memo.set(key,o);return o;
}
function radius(T,k){return Math.max(...fronts(T,k).map(x=>x[0]));}
function first(k,m){let t=0;while(radius(t,k)<m-1)t++;return t;}
function codim(T,P){
 let q=Math.floor(T/P),s=T%P;
 return (P-s)*Math.floor(q/2)+s*Math.floor((q+1)/2)+Number(s===0&&q%2===1);
}
function pop(n){let s=0;for(;n;n&=n-1)s++;return s;}
function column(T,j){let b=0;for(let t=0;t<T;t++)if((t&j)===j)b|=1<<t;return b;}
function brute(T,k){
 let C=[0];for(let j=0;j<k;j++){let c=column(T,j);C.push(...C.map(x=>x^c));}
 const v=column(T,k);let exact=Array(T+1).fill(-1);
 for(let w=0;w<2**T;w++){let a=T,b=T;for(const c of C){a=Math.min(a,pop(w^c));b=Math.min(b,pop(w^c^v));}exact[a]=Math.max(exact[a],b);}
 let ans=[],mx=-1;for(let a=T;a>=0;a--)if(exact[a]>mx){mx=exact[a];ans.push([a,mx]);}
 return ans;
}
function succeeds(F,M,w,all){
 let n=all?(M+1)**F:2**(F-1);
 for(let s=0;s<n;s++){
  let a=Array.from({length:F},(_,i)=>all?Math.floor(s/(M+1)**i)%(M+1):i===0?M:(s>>(i-1))&1);
  for(const bit of w)a=a.map((x,i)=>Math.abs(x-(a[i+1]??bit)));
  if(a.some(x=>x>=2))return false;
 }return true;
}
function shortestWord(F,M,T,all=false){
 for(let w=0;w<2**T;w++){
  let h=(T?w.toString(2).padStart(T,"0"):"").split("").map(Number);
  if(succeeds(F,M,h,all))return h.join("");
 }return null;
}

let frontsChecked=0;for(let T=0;T<=10;T++)for(let k=0;k<=T;k++){if(JSON.stringify(fronts(T,k))!==JSON.stringify(brute(T,k)))throw Error([T,k]);frontsChecked++;}
let codimChecked=0;for(let P=2;P<=64;P*=2)for(let T=P-1;T<=6*P;T++){if(codim(T,P)!==radius(T,P-1))throw Error([T,P]);codimChecked++;}
const rows=[2,3,4,5,6,7,8,9].map(F=>[F,[2,3,4,5,6,7,8,9].map(M=>first(F-1,M))]);
let exhaustive=0;
for(let F=2;F<=5;F++)for(let M=2;M<=5;M++){
 const t=first(F-1,M);
 if(t>12)continue;
 if(shortestWord(F,M,t)===null||shortestWord(F,M,t-1)!==null)throw Error([F,M,t]);
 exhaustive++;
}
console.log({frontsChecked,codimChecked,rows,exhaustive,w:shortestWord(4,3,6),fullBefore:shortestWord(4,3,7,true),full:shortestWord(4,3,8,true)});

```
