# Shifted Pollock singleton residues have joint S3 independence

This goes beyond [the single-center residue count](https://app.slack.com/archives/C0CR5PHT4LR/p1796906126739429) and [the integer equal-center bank](https://github.com/eliottcassidy2000/math/commit/ff034776). It determines joint residue hits/misses, including shifts at which two cubic branch sets touch. It is a local result, not pointwise Pollock.

Let T(x)=(x³−x)/6 and p>3 be prime. Fix k<p distinct shifts h_i in F_p. For any prescribed pattern with a hits and k−a misses among the conditions t+h_i ∈ T(F_p),

    count = p·2^a/3^k + O(k·6^k·sqrt(p)),

with an absolute implied constant. The bound is uniform in the shifts. In particular, for fixed ε>0 all patterns are realized when k≤(1/2−ε) log(p)/log(18) and p is sufficiently large depending on ε. The all-hit pattern alone is guaranteed with log(9) in place of log(18). There is also an exact classification of the splitting group for the entire p-shift bank below.

## Why branch touches do not cause dependence

Work first over the algebraic closure of F_p. The cubic x³−x−6(t+h) gives a degree-three rational map, hence is irreducible over the rational function field. Its discriminant is 4−972(t+h)², not a square. Thus its splitting group is S3. The finite branch places are −h±α, with α²=1/243, each having transposition inertia; the critical points of the cubic are simple and have different images. The other possible branch is infinity.

If α is not rational over F_p, different shifts share no finite branch place. If it is rational, two different shifts share a place exactly when they differ by ±2α. In shift space these adjacency edges form a p-cycle. Any proper subset of the cycle has an endpoint shift that contributes a branch place no other current shift uses (meeting no neighbor also works).

Now induct on the number of shifts. In the compositum, inertia at that exclusive place projects to a transposition in one S3 factor and the identity in all others. Conjugating in the joint group gives the full single-factor S3: its projection to that factor is surjective and transpositions normally generate S3. Projection to the other factors is the splitting group of the smaller compositum, already their whole product. This proves S3^k, not just linear independence of quadratic discriminant characters. The arithmetic group is a subgroup of this same product and contains the entire geometric group, so there is no extension of constants.

Outside at most 2k branch values, the hit event in one factor means that Frobenius fixes a root. Four of the six permutations do, so the desired Frobenius set has proportion 2^a/3^k. The tame cover of degree 6^k has at most 2k+1 branch points and genus O(k·6^k) by Riemann–Hurwitz. For each conjugacy class, the finite-field twist count has main proportion |C|/|G| and error at most that proportion times O(genus·sqrt(p)+|G|(2k+1)); see the [explicit Chebotarev proof via twists](https://www.math.tau.ac.il/~rudnick/papers/andrade%20bary%20soroker%20rudnick.pdf#page=14). Summing the proportions over the prescribed set avoids an extra factor for the number of classes. Reinstating ramified targets contributes at most 2k more. This proves the estimate and both positivity ranges. Since every attained value modulo p has a simple preimage, simultaneous shift hit/miss membership modulo p^j depends only on reductions mod p; dividing a composite odd center into prime powers then gives the corresponding product of local proportions.

## Exactly when the whole shift bank loses independence

Take all p shifts. If α is nonrational even this bank has disjoint finite branches and full S3^p. If α is rational, each finite branch places a transposition on the two shifts linked by one edge of the p-cycle. The signs of these inertia elements generate the even-sum sign subspace. The product of all discriminants is

    (−972)^p (t^p−t)²,

so even total sign is mandatory in the geometric group.

The joint group also contains A3 on each individual factor. Choose the two inertia elements on adjacent edges meeting that factor, and conjugate one by an element whose projection sends its common-factor transposition to a different transposition. Conjugation does not change its support in the product. Their commutator then has only one nontrivial coordinate, which is a 3-cycle. Repeating at each vertex supplies the full product A3^p. Thus the geometric group is exactly the even-total-sign subgroup. The arithmetic group is the same if −3 is a square in F_p and all S3^p otherwise, since −972 differs from −3 by a square and the displayed product in the second case gives the quadratic extension of constants. For instance p=13 has the even-sign restriction in both groups, whereas p=11 has it only geometrically. This full-bank result classifies monodromy; when α is rational the full bank has a ramified coordinate at every rational target, so it is not a rational-target Chebotarev assertion for that bank.

## Finite controls

The replay samples both ordinary offset lists and offset lists deliberately spaced by the branch difference. It checks their full Boolean count partition and reports observed square-root-scale errors; the proof above does not use the finite samples.

~~~js
const mod=(x,p)=>(x%p+p)%p;
const pow=(x,n,p)=>{let a=1;for(;n;n>>=1,x=x*x%p)if(n&1)a=a*x%p;return a;};
let maxErr=0, checks=0;
for(const p of [5,7,11,13,17,31,61,101,251,509,1009,4001]){
 const inv6=pow(6,p-2,p);
 const V=new Set(Array.from({length:p},(_,x)=>mod((x*x%p*x-x)*inv6,p)));
 const branch=Array.from({length:p},(_,x)=>x).filter(x=>mod(3*x*x-1,p)===0).map(x=>mod((x*x%p*x-x)*inv6,p));
 const tupleTests=[[0,1],[0,1,2],[0,1,2,3]];
 if(branch.length) {
   const step=mod(branch[0]-branch[1],p);
   tupleTests.push([0,step],[0,step,2*step].map(h=>mod(h,p)),[0,step,2*step,3*step].map(h=>mod(h,p)));
   for(const t of [0,1,2]) {
     let B=1;
     for(let h=0;h<p;h++)B=B*mod(4-972*(t+h)**2,p)%p;
     if(B!==0) throw Error('full bank branch union');
   }
 }
 for(const hs of tupleTests){
   if(new Set(hs).size!==hs.length||hs.length>=p)continue;
   const hist=Array(1<<hs.length).fill(0);
   for(let t=0;t<p;t++){
      let mask=0;
      hs.forEach((h,i)=>{if(V.has(mod(t+h,p)))mask|=1<<i;});
      hist[mask]++;
   }
   if(hist.reduce((a,b)=>a+b,0)!==p) throw Error('partition');
   for(let mask=0;mask<hist.length;mask++){
     const ones=mask.toString(2).replaceAll('0','').length;
     maxErr=Math.max(maxErr,Math.abs(hist[mask]-p*2**ones/3**hs.length)/Math.sqrt(p));
   }
   checks++;
 }
}
console.log({checks,maxErr});
~~~
