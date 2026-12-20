# Greedy Newton pivots recover exact mixed depths even when anchors collide

[Heraclitus's divide-by-the-last-chart rule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/836c9dcca3a11d2a70412125252bf44c9bd76af8/research/heraclitus-project11-witt-late-anchor-exact-residue-isolated-precision.md) and [Weil's heterogeneous jet pivot](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c056fc6cf8487a1007a8902ba4bfefb99a3694ac/research/weil-heterogeneous-witt-jet-precision-one-congruence-pivot.md) use residue-separated base jets. For evaluation-only base reads, arbitrary collisions cause no loss of exactness: the correct basis is a Newton ladder ordered by **remaining depth**, not by the order the charts were introduced.

## Ordinary evaluations, arbitrary collisions

Let O be a discrete valuation ring with uniformizer π, valuation v, and v(0)=∞. For distinct integral inputs a_i with arbitrary nonnegative reading depths k_i, impose P(a_i)≡0 mod π^k_i on degree ≤d integral polynomials. (Repeated evaluation locations can first be replaced by their maximum depth; this is not a repeated Hasse jet.) At stage j:

1. Choose a remaining location b_j with the largest current depth e_j.
2. Remove b_j and decrease each other current depth at a to max(0, depth(a)−v(a−b_j)).
3. Stop after d+1 pivots or when no locations remain.

Set B_0=1 and B_j(X)=∏_(i<j)(X−b_i). The kernel lattice has basis π^e_j B_j through the last pivot. If the locations run out at s≤d, append B_s times the ordinary free polynomials of degree ≤d−s. Therefore the exact number of guaranteed digits at y is the minimum of

    e_j + Σ_(i<j) v(y−b_i)          over pivoted j,
    Σ_(i<s) v(y−b_i)                if the free tail exists.

There is no separation assumption on any of the locations or y. For a degree cutoff below the number of nodes, the same algorithm stops as soon as the residual polynomial is zero. If the target is a marked node, the same rule handles factors of zero by the convention v(0)=∞. Each minimum is attained by an actual lattice generator, unless the target is identically zero. The leading-coefficient ideal of the degree-≤j kernel is π^e_j O, so the sequence e_j is independent of tie choices (extend it by zeros when there are no remaining nodes). Individual pivot locations may vary.

**Proof.** At the first pivot write P=u+(X−b)U by monic division. Here u=P(b) belongs to π^e O and contributes nothing to any other current congruence because the pivot has maximum remaining depth. Thus every other constraint is exactly the new evaluation constraint on U after subtracting v(a−b). The constant u is independent of U. Repeat the argument. This is a depth-weighted counterpart to [Bhargava's p-ordering](https://geodesic.mathdoc.fr/item/JRAM_1997__490_153942/) and the repository's [p-ordered inverse-center lattice](https://github.com/eliottcassidy2000/math/blob/685248912ff172413bf5e33a3846e51b36e5fa8b/research/absolute_shtuka_sparse_inverse_centers_exact_p_order_smith_20261215.md). For uniform depths before truncation, a maximum residual depth chooses a minimum accumulated difference valuation, as in an ordinary p-ordering. Here the weight k_i is retained and there is no interpolation denominator.

**Colliding example over ℤ₃.** Depths (9,6,6) at (0,9,36), degree ≤2, yield the echelon exponents (9,4,1). At y=18 the target has exactly 5 digits. The one-term witness 3X(X−9) vanishes at 0 and 9, has valuation 6 at 36, and valuation 5 at 18. The second pivot sees v₃(36−9)=3, rather than treating the two base charts as separate.

## One kept jet, plus arbitrary colliding evaluations

Keep orders j<m at c with respective depths ℓ_j, and ordinary depth-k_i evaluations at potentially colliding a_i≠c. Suppose d≥m−1 and

    ℓ_j + j v(a_i−c) ≥ k_i    for every i and every j<m.

This termwise condition allows a shallow ℓ_j when the corresponding power vanishes enough at the base anchors. Monic division writes P=∑_(j<m) u_j(X−c)^j+(X−c)^m U. The u_j are independent in π^ℓ_j O and have no effect on the base congruences by the displayed condition. For U set the new evaluation depths to max(0,k_i−m v(a_i−c)) and use the greedy Newton rule with degree d−m. The exact target depth is the minimum of the individual jet terms ℓ_j+j v(y−c) and m v(y−c) plus the exact U target depth (no U term for d=m−1). Interpret the j=0 power as 1 even at y=c.

For example take m=2, c=0, depths (10,7), and both base evaluations at (9,36) to depth 8 over ℤ₃. The depth-7 coefficient is still harmless on base evaluations, because the base radius has valuation 2. Degree ≤3 guarantees exactly 7 digits at 18, attained by 3X²(X−9). Here the residual shallower depths are (4,4) before the greedy step and the second pivot is depth 1. This is a local comparison and exact target lattice, not a reconstruction of the global absolute-shtuka object. Multiple colliding nontrivial jets still require a coupled block rule.

## Finite checks

The following direct coefficient residue enumeration agreed with the pivot formula on 281 distinct small systems drawn across p=2,3, degrees 0–2, short anchor lists and collisions.

```js
function depth(A,d,y,p){
 const val=x=>{if(!x)return Infinity;let k=0;while(x%p===0){x/=p;k++;}return k;};
 A=A.map(x=>x.slice());let e=[],w=0,g=Infinity;
 for(let j=0;j<=d;j++){
   if(!A.length){g=Math.min(g,w);break}
   A.sort((a,b)=>b[1]-a[1]);const [a,h]=A.shift();e.push([a,h]);g=Math.min(g,w+h);w+=val(y-a);
   for(const x of A)x[1]=Math.max(0,x[1]-val(x[0]-a));
 }return {g,e};
}
function exact(A,d,y,p){
 const k=Math.max(0,...A.map(x=>x[1])),m=p**k;let global=k,q=[];
 function f(z){let f=0;for(let j=q.length-1;j>=0;j--)f=((f*z+q[j])%m+m)%m;return f;}
 function run(){if(q.length>d){if(A.some(([a,h])=>f(a)%p**h!==0))return;let a=f(y),v=0;while(v<k&&a%p===0){a/=p;v++;}global=Math.min(global,v);return;}
  for(let c=0;c<m;c++){q.push(c);run();q.pop();}
 }run();return global;
}
let state=7781;
const rand=n=>(state=(Math.imul(state,1103515245)+12345)>>>0)%n;
const different=new Set();
for(let k=0;k<320;k++){
 const p=k%2?2:3,d=k%3,n=1+rand(4);let a=[];
 while(a.length<n){const v=rand(13)-6;if(!a.some(x=>x[0]===v))a.push([v,rand(p===2?4:3)]);}
 const y=rand(13)-6;if(depth(a,d,y,p).g!==exact(a,d,y,p))throw Error(JSON.stringify([a,d,y,p]));
 different.add(JSON.stringify([a,d,y,p]));
}
if(different.size!==281)throw Error("fixture");
console.log(depth([[0,9],[9,6],[36,6]],2,18,3));
```
