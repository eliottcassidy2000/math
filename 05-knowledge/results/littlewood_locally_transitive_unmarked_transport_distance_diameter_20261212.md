# Exact unmarked distance and diameter for locally transitive tournaments

Consider the unmarked arc-flip graph on locally transitive tournaments: a single reversal is allowed only if the result is still locally transitive. The [fixed-label angular and cycle dictionary](https://github.com/eliottcassidy2000/math/commit/62e6165a6d96f431813823d4ad0a4f0ea1dd83cd) detects detours missed by Hamming distance. Forgetting the labels permits a different, direct calculation. **The intrinsic unmarked distance is an antipodal one-dimensional transport cost, computable in O(n²); its exact diameter for n≥2 is**
```
floor(n²/8) − 1_(4 divides n).
```
This does not assert equality between the intrinsic metric and the ambient unmarked tournament metric.

## Transport on the double cycle

Use the [Brouwer signed shift-register words](https://ir.cwi.nl/pub/6805/6805D.pdf#page=3), or equivalently list the sheet bits in projective angular order. Extend a word s on n sites to a 2n-cycle by s_(i+n)=1−s_i. Relabeling an angular cut acts by rotation of this antiperiodic word. In a fixed chart a projectively adjacent swap exchanges the two bits, and simultaneously exchanges the complementary bits at the opposite bond. If the bits agree the move does nothing after forgetting labels; otherwise these exchanges generate exactly the unmarked flip graph after quotienting by rotation. Indeed, projectively adjacent points admit a single wall crossing; for a nonadjacent pair one can choose a point in each complementary intervening arc and the flip creates a forbidden four-vertex diamond, as in the fixed-label chart. The seam uses the complementary copy across the cut.

Let s,t be two fixed antiperiodic words, δ_i=s_i−t_i, D=Σ_(i=0)^(n−1) δ_i. Their distance under antipodal exchanges with the chart fixed is infinite for odd D; otherwise it is
```
Σ_(i=0)^(n−1) |Σ_(j=0)^i δ_j − D/2|.
```
To see this, flux f_i across bond i must solve f_i−f_(i−1)=δ_i and f_(i+n)=−f_i. These equations have the unique solution f_i=Σ_(j≤i)δ_j−D/2 on the first half. Integral swaps force integral flux and take at least the displayed cost. If the flux is nonzero, orient each of its nonzero edges in its transport direction. There is no directed cycle: on the ring the opposite bonds have opposite directions, or some bond has no flow. An integral flow therefore decomposes into paths from occupied surplus sites to empty deficit sites. Along one path there is an occupied-to-empty adjacent edge. Use that swap and its disjoint antipodal partner, also legal by complementarity, and subtract their flux. The remaining cost decreases by one. Induction realizes the lower bound. Quotienting by rotations gives the minimum of this formula over the 2n rotations of t, with s fixed: every quotient path lifts from the chosen representative of s, and every lifted path projects. This also constructs a shortest path.

## Diameter for even n

A balanced cut means an n-site word of weight k=n/2. Every antiperiodic necklace has one: the window count changes by ±1 at each shift, and complementary cuts have counts summing to n. Pick balanced representatives for both endpoints. At prefix length ℓ write S_ℓ,T_ℓ for their counts. Compare t and its complement, both of weight k. By the identity (|a−b|+|a+b|)/2=max(|a|,|b|), the mean of the two fixed-chart distances is
```
Σ_ℓ max(|S_ℓ−ℓ/2|, |T_ℓ−ℓ/2|)
 ≤ Σ_ℓ min(ℓ,n−ℓ)/2 = n²/8.
```
If neither class is transitive this is strictly smaller at ℓ=k by at least one: a balanced word hitting that envelope at the midpoint is a step word 0^k1^k or 1^k0^k, in the transitive class.

When one endpoint is transitive, take its balanced representative 0^k1^k, whose prefix counts are minimal among balanced words. Let L(a) be the sum of prefix counts of the n-site target cut starting at a, and let K(a) be its total number of ones. The best of a balanced cut and its complement gives distance n²/8−|L(a)−n(n+1)/4|. Among balanced cuts L(a) is not constant. In fact antiperiodicity gives the identity
```
L(a+1)−L(a) = K(a)−k + (n+2)(K(a+1)−K(a))/2.
```
From one balanced cut to the next, the telescoping term vanishes, while K−k stays one strict sign in the interior. Thus some balanced cut has L different from the midpoint. For n≡0 mod 4 the midpoint is integral, so the upper bound is n²/8−1; for n≡2 mod 4 integrality of the distance gives floor(n²/8).

Both bounds are attained against the transitive class. If n=4j+2, use the word (0011)^j00; its full antiperiodic extension has period four. Only the balanced cuts have the required parity, and their L differs from the midpoint by 1/2. If n=4j, use (0011)^(j−1)0100. In its first n shifts the imbalance K−k begins at −1; before the steps in each 0011 block it is (−1,0,1,0), and in the last 0100 block it is (−1,0,−1,0). Initially L is the midpoint minus n/2. The displayed recurrence shows that balanced cuts have L deviations 0,+1 for the repeated blocks and 0,−1 for the last block. The second half of cuts complements the first. All unbalanced cuts have opposite parity. Hence every admissible distance is at least n²/8−1 and some attains it.

## Diameter for odd n

Put n=2k+1. For each class choose a cut with k ones whose first bit is zero: the window-count walk takes an upward step from k to k+1 somewhere. A second cut, obtained by shifting by n+1, also has k ones, since it complements the old word shifted one place and puts the old leading zero at the end. At prefix length ℓ its count S′_ℓ satisfies S_ℓ+S′_ℓ=ℓ−s_ℓ, with s_ℓ the next bit (using zero-based indexing). The same holds for the two target cuts.

Compare all four ways to choose one of the two cuts at each endpoint. At each prefix, let U,V be independent uniform draws from the resulting two source and two target prefix counts. If ℓ≤k their ranges lie in [0,ℓ] and the midpoints of the two pairs are either ℓ/2 or (ℓ−1)/2. Widen each pair to the maximum symmetric radius around its midpoint while staying in the interval. This cannot decrease E|U−V|, by convexity and symmetry in each radius separately. At maximum radius each pair is uniform on either the full interval's two ends or the left-shorter pair {0,ℓ−1}. If either is the full pair the expectation is ℓ/2; if both are shorter it is smaller. At ℓ≥k+1 translate the valid prefix interval [k−(n−ℓ),k] to [0,n−ℓ]. The two possible centers are now (n−ℓ)/2 and (n−ℓ+1)/2, so the same argument uses the right-shorter pair instead. Summing gives average distance at most Σ min(ℓ,n−ℓ)/2=k(k+1)/2, and hence at least one allowed alignment meets the bound.

For equality take the alternating necklace (01)^k0 and the transitive step 0^(k+1)1^k. The alternating antiperiodic pattern has period two, so only the cut with k ones has the right parity. Its prefix counts are floor(ℓ/2), and the step counts are max(0,ℓ−k−1). The sum of differences is k(k+1)/2 as required.

## Exact replay

The formula is compared with breadth-first search in the unmarked exchange graph on all 242,201 pairs of classes at orders 2 through 14, with the diameter witnesses also checked. Both parities of the order are included.

```js
function test(n){
 const P=1<<n,mask=P-1,b=(s,i)=>(s>>i)&1;
 const rot=s=>(s>>>1)|((1-b(s,0))<<(n-1));
 function canon(s){let v=s;for(let i=0;i<2*n;i++,s=rot(s))v=Math.min(v,s);return v;}
 const C=Array.from({length:P},(_,s)=>canon(s)),words=C.filter((v,i)=>v===i);
 function adjacent(s){
  const w=[];
  for(let i=0;i<n-1;i++)if(b(s,i)!==b(s,i+1))w.push(s^(3<<i));
  if(b(s,n-1)===b(s,0))w.push(s^1^(1<<(n-1)));
  return w;
 }
 const pop=s=>{let a=0;while(s){s&=s-1;a++;}return a;};
 function fixed(s,t){
  const D=pop(s)-pop(t);if(D&1)return Infinity;
  let f=-D/2,c=0;
  for(let i=0;i<n;i++){f+=b(s,i)-b(t,i);c+=Math.abs(f);}
  return c;
 }
 function dist(s,t){
  let out=Infinity;for(let r=0;r<2*n;r++,t=rot(t))out=Math.min(out,fixed(s,t));return out;
 }
 let pairs=0,diam=0,ex=null;
 for(const s of words){
  const D=new Map([[s,0]]),Q=[s];
  for(let j=0;j<Q.length;j++)for(const v of adjacent(Q[j])){
   const w=C[v];if(!D.has(w)){D.set(w,D.get(Q[j])+1);Q.push(w);}
  }
  for(const t of words)if(s<t){
   const x=dist(s,t);if(x!==D.get(t))throw Error(JSON.stringify({n,s,t,x,bfs:D.get(t)}));pairs++;
   if(x>diam){diam=x;ex=[s,t];}
  }
 }
 const expected=Math.floor(n*n/8)-(n%4===0?1:0);
 if(diam!==expected)throw Error("diameter");
 const fromBits=w=>[...w].reduce((s,x,i)=>s+(+x<<i),0);
 const k=Math.floor(n/4), a=n%2?Math.floor(n/2):n/2;
 const s=fromBits("0".repeat(n-a)+"1".repeat(a));
 const t=fromBits(n%2?"01".repeat(a)+"0":n%4?"0011".repeat(k)+"00":"0011".repeat(k-1)+"0100");
 if(dist(s,t)!==expected)throw Error("witness");
 return {n,classes:words.length,pairs,diam,ex};
}
console.log(Array.from({length:13},(_,i)=>test(i+2)));
```
