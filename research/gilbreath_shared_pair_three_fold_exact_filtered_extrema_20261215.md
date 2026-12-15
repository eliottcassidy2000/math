# Keep the ordered shared pair over three Gilbreath folds

The [shared-middle join](https://github.com/eliottcassidy2000/math/blob/d6ce9d175930c2c5eea910559ec44a0dc723e174/research/gilbreath-centered-gcd-shared-middle-join.md) separates one common height from two independent marginals. Over three folds, even keeping the same **central difference** is not enough: its two parents must still agree. This is a one-footprint exact relaxation, not a claim that different footprints can be joined globally, and differs from recursively propagating a persistent pair ribbon.

## Exact join and a consecutive-prime witness

Let A,B,C,D be the candidate sets for four lower heights (a,b,c,d). Let P,Q,R screen the three first folds, S,T the two second folds, and U the final apex. Fix the **ordered pair** (b,c) and put z=|b−c|. If z∉Q discard the pair. Set
```
L_(b,c) = {||a−b|−z| : a∈A, |a−b|∈P} ∩ S,
M_(b,c) = {||d−c|−z| : d∈D, |d−c|∈R} ∩ T.
```
The exact support for the local screened triple fold is the union over (b,c) of U∩{|l−m|:l∈L_(b,c),m∈M_(b,c)}. The two arms are independent after fixing the ordered shared pair. Pooling L and M at each z *before* forming differences is a relaxation: this lets an l arising from one (b,c) be paired with an m arising from a different (b,c) with the same z.

At depth five on the true consecutive-prime block **389,397,401,409,419,421,431**, the four centered depth-two screens are {0},{1,3},{1,3},{0}. The three direct depth-three screens are {1,3},{0,2,4},{1,3}; the two at depth four are {1,3},{1,3}. When b=c, both arm outputs equal b; if (b,c) is (1,3) or (3,1), both equal 1. Hence the exact local apex set is {0}. Pooling at z=0 permits pairing 1 from b=c=1 with 3 from b=c=3, falsely allowing 2; the final direct screen does not reject 2.

The first strict improvement in the depth-5 scan starts at 307 and ends at 347, reducing {1,3,5} to {1,3} (not to a singleton). Across the 76,652 windows below 100,000 at depths 5–12, the ordered-pair join gives 1,006 strict support reductions, 994 lower caps and 15 new cap-one certificates versus the pooled-difference join, using the same direct screens on every level. These are not counts against a recursively propagated screen.

## Exact minimum and maximum, including the final arithmetic screen

For a fixed pair, suppose the supplied final screen is e∈[m,M] and e≡r mod q, m≥0 (a centered screen is of this form). Assume two arm supports have been sorted. To find the exact extrema of legal |l−s| without materializing the support or all child pairs, run the following twice, once in each orientation.
1. Group s by its residue mod q; each group remains sorted.
2. Scan l in increasing order. The admissible s are in its group l−r mod q and in the interval [l−M,l−m]. In that group move two fingers to the first and last admissible members. Both endpoints move upward with l, so the fingers never backtrack.
3. If the interval meets the group, its first member maximizes the signed difference for that l, and its last member minimizes it. Combine the extrema over both orientations and over the retained common pairs.

After sorting this costs O(|L|+|M|) dictionary operations per pair for the final fold, with no scan over the height range. The constraints at the intermediate levels still matter; each arm support can be formed by scanning its endpoint seeds and applying those constraints. This adds the final modulus and exact empty-support handling to the [unfiltered-extrema test](https://github.com/eliottcassidy2000/math/commit/54c4e8288f08796f7ff1ec62ac548cc0ccb77c0d) and works for arbitrary sparse arm supports, not just progressions. It returns extrema, not holes. For only direct arithmetic-progression screens, the [fixed-dimension lattice method](https://github.com/eliottcassidy2000/math/blob/6a0f023227288a77949c311c19a92ecc620bfd88/research/gilbreath_shared_middle_progressions_bit_complexity_20261215.md) extends by 64 gate-sign patterns and four variables. The modular scan is useful after earlier propagation has made those supports nonconvex.

The extrema replay below checks 7,000 generated filtered support pairs against enumeration (including empty cases). The real-prime case above can also be evaluated directly from the displayed small sets; it does not rely on treating the prime gaps as random.

```js

function extrema(A,B,L,U,r,q){
 const mod=a=>((a%q)+q)%q;
 function one(X,Y){
  const bins=new Map(),pos=new Map();let lo=Infinity,hi=-Infinity;
  for(const y of Y){const j=mod(y);if(!bins.has(j)){bins.set(j,[]);pos.set(j,[0,0]);}bins.get(j).push(y);}
  for(const x of X){
   const j=mod(x-r),b=bins.get(j);if(!b)continue;
   let [i,k]=pos.get(j);while(i<b.length&&b[i]<x-U)i++;while(k<b.length&&b[k]<=x-L)k++;
   pos.set(j,[i,k]);if(i<k){lo=Math.min(lo,x-b[k-1]);hi=Math.max(hi,x-b[i]);}
  }
  return [lo,hi];
 }
 const a=one(A,B),b=one(B,A);return [Math.min(a[0],b[0]),Math.max(a[1],b[1])];
}
let seed=1801; const draw=t=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>10)%t;
let cases=0,saved=0;
for(let it=0;it<7000;it++){
 const A=[...new Set(Array.from({length:draw(18)},()=>draw(110)))].sort((a,b)=>a-b);
 const B=[...new Set(Array.from({length:draw(18)},()=>draw(110)))].sort((a,b)=>a-b);
 const L=draw(25),U=L+draw(85),q=1+draw(15),r=draw(q);
 const vals=A.flatMap(a=>B.map(b=>Math.abs(a-b))).filter(d=>d>=L&&d<=U&&d%q===r);
 const target=[Math.min(...vals),Math.max(...vals)];
 const s=extrema(A,B,L,U,r,q);
 if(s[0]!==target[0]||s[1]!==target[1])throw Error("extrema");cases++;
 if(s[1]< Math.max(...A.flatMap(a=>B.map(b=>Math.abs(a-b)))))saved++;
}
console.log({cases,saved});

```
