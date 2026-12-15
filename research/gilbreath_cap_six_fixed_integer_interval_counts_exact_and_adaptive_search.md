# Fixed integer interval counts versus adaptive searches for the late wall

With cap six and its binary parity supplied, use [Shannon’s reduction](https://github.com/eliottcassidy2000/math/blob/c66f30aba25e7c073cf33f3c0416ddac2ea12da9/research/gilbreath_cap_six_wall_fixed_coordinates_vs_short_aggregate_20261215.md). Write x_i for the separator bit (known parity converts it to or from the unknown high bit at i); these bits independently range over {0,1}. We read the **exact sum of separator bits on a contiguous interval**. As raw high-bit queries these have the canonical parity-dependent ± signs. We do not allow arbitrary signs after converting to separator bits, arbitrary integer coefficients, or unrestricted subsets. A clean study; no claim about supplied parity or cap validity.

The two-million-prime chart at depth 161 needs **exactly 21 fixed interval counts**, even when their full integer answers may be decoded nonlinearly. An adaptive bank needs **at most eight** in the worst case for this same all-alternatives decision. The eight-million-prime cap-six fixture has an upper bound of ten adaptive counts, versus the existing 25 direct fixed interval counts. None of these are claims to certify the starting cap.

## A fixed-bank theorem

Let the safety predicate require x_0,…,x_(a−1)=0, x_a=1, and a hit in each of m inclusion-minimal residual intervals of length at least two. Residual intervals lie strictly to the right of a and have common intersection. Then the fixed cost is exactly m+1+[a>0]. This includes the two-million fixture, with a=5,m=19. We use half-open notation [l,r) in the proof.

Each interval sum has two prefix boundary addresses, its endpoints l,r. An adjacent swap x_(j−1)↔x_j reports a difference if and only if j is one of the two boundaries. Therefore a pair of boards with different safety values differing only by such a swap makes boundary j compulsory.

* Each residual start and end is compulsory. For start l, set I empty and all other residual sites to 1. Moving the separator at l−1 to l hits I, and no other residual interval becomes empty: any interval whose only available site was l−1 also contains l (it has length at least two), unless it already has an unaffected separator. This is valid when l−1>a. For l=a+1 use the compulsory singleton's right-boundary test below. For an end r, swap at r−1,r; at the very end of the board a single flip at the extreme coordinate forces the final boundary. All witness boards respect the supplied parity and cap, not necessarily prime-origin constraints.
* The singleton forces its right boundary a+1: choose a passing board with x_(a+1)=0 and every other residual bit 1, and swap x_a=1 into a+1. For a>0, its left boundary a is forced similarly by swapping into the initial zero prefix. For a=0, boundary 0 is forced by a single flip of x_0. For a>0 boundary 0 is forced by a flip of the first prefix bit on a safe board.

The m residual starts are distinct and so are their ends. The common intersection puts all ends strictly above all starts. The only possible overlap with the added boundaries is a+1 as the first residual start. Counting two endpoints per read already gives the theorem except when a>0 and that overlap occurs. There m+1 queries would have to pair off exactly 2m+2 compulsory boundary addresses: the associated prefix-sum graph is a perfect matching, with no repeated address.

For contradiction take a binary potential v on prefix positions constant across each queried pair. Then the signed edge increments z_i=v_(i+1)−v_i are invisible to every interval sum. Choose v as follows:
1. If a and a+1 are paired to each other, set v_0=0 and v_a=v_(a+1)=1.
2. Otherwise set v_a=1,v_(a+1)=0, and choose v_0 as required by its matching edge (if free, use 0).

Extend v constantly on the remaining matching pairs and monotonically through the initial prefix (possible since v_0≤v_a and there is no intervening queried boundary). Let x have the required zero prefix, the required singleton 1, and residual value 1 at every coordinate except where z_i=+1. This x is safe: two consecutive potential increments cannot both be +1, and all residual intervals have length at least two. The array y=x+z is still binary and gives exactly the same query answers. In case 1 it has a nonzero prefix; in case 2 its singleton is 0. This rules out m+1. The ordinary strategy, one count per required interval plus the initial-prefix count, attains the bound.

This uses integer unit-weight interval counts. [Euler’s broader fixed Boolean zero-test theorem](https://github.com/eliottcassidy2000/math/blob/89cc48f51f42f4aebec64186e3241460919f6d0e/research/gilbreath-fixed-zero-test-bank-exact-minimal-interval-price.md) allows arbitrary subsets but reads less per query; the endpoint argument is what permits full integer replies here.

## Adaptive interval search

For a family of g minimal intervals with common point, order by increasing starts l_i and ends r_i. In inclusive notation set R=min_i r_i. For each i ask whether [l_i,R] has a separator. This is a monotone yes-prefix in i. Binary search locates the last yes index j in at most ceil(log₂(g+1)) queries, including j=0. If j=g all intervals are hit. Otherwise, none of the remaining intervals is hit on its left portion and their right portions [R+1,r_i] are nested. One query of the smallest remaining right portion decides all of them. This strategy uses only zero-versus-positive answers; exact counts are not needed adaptively for this upper bound.

Sort an arbitrary minimal family by right endpoints. Cut off the maximal initial group with common point at the first right endpoint, and continue. Cost per group is at most min(g,ceil(log₂(g+1))+1); add one for each nonempty forced prefix and the singleton. This need not be the optimal adaptive cost.

## Prime-use boundaries and replay

These lists use the supplied handoff depths verified by the [original replay](https://github.com/eliottcassidy2000/math/blob/c66f30aba25e7c073cf33f3c0416ddac2ea12da9/research/gilbreath_cap_six_wall_fixed_coordinates_vs_short_aggregate_20261215.md) and [eight-million replay](https://github.com/eliottcassidy2000/math/blob/28b3b0ea37816fbf58d56ed13c8a356254654670/research/gilbreath_cap_six_wall_xor_equals_coordinate_and_eight_million_20261215.md). Recover the constraint list independently by only sieving prime residues and shifting one Pascal trace. For the two-million chart the 19 intervals to the right of index 5 all meet [24,45]. The eight-million chart has two groups of sizes 2 and 21 to the right of index 1. The list and proof do not certify the given starting caps. For the actual safe word, witness reads can be cheaper than a full decision protocol; these budgets concern **every** row admitted by the promise.

| Prime prefix | Depth supplied | Fixed upper | Adaptive upper |
|---:|---:|---:|---:|
| 10,000 | 56 | 14 | 11 |
| 100,000 | 92 | 18 | 10 |
| 1,000,000 | 141 | 22 | 11 |
| 2,000,000 | 161 | **21 exact** | **8** |
| 8,000,000 | 171 | 25 | **10** |

Archive transfers: the [June dual pigeonhole cap](https://github.com/eliottcassidy2000/math/blob/02f9ca106b1e531144deffa43b17f84982e01ea0/07-reflections/lrc-dual-pigeonhole-cap-face-s593.md) distinguishes mass on an interval from the number or location of components; here exact count is allowed but cannot move a compulsory endpoint. The [weighted Motzkin rail](https://github.com/eliottcassidy2000/math/blob/606ba1d609fffddbadbbbbd556d0bfe51877eec6/05-knowledge/results/harmonic_triangle_motzkin_rail_second_order_entropy_20261210.md) preserves mandatory earliest/latest slots after forgetting interior placements; here monotone hit ranks summarize all interior separators for a common-point family. The [penultimate half-gap screen](https://github.com/eliottcassidy2000/math/blob/64afcf6de6e1a911e3587974b8648ec77745e35b/research/gilbreath_penultimate_rail_gcd_pascal_prime_half_gap_screen.md) needs actual heights to know a sign; those early arithmetic tests are distinct from the promised late-wall predicate used in this note.

~~~js
function wall(n,d){
 const lim=Math.ceil(n*(Math.log(n)+Math.log(Math.log(n))))+100,U=new Uint8Array((lim>>1)+1),v=new Uint8Array(n-1);
 for(let p=3;p*p<=lim;p+=2)if(!U[p>>1])for(let j=p*p;j<=lim;j+=2*p)U[j>>1]=1;
 let k=0;for(let p=3;p<=lim&&k<n-1;p+=2)if(!U[p>>1])v[k++]=(p>>1)&1;
 if(k!==n-1)throw Error("sieve");
 for(let h=1;h<v.length;h*=2)for(let a=h;a<v.length;a+=2*h)for(let j=a;j<Math.min(a+h,v.length);j++)v[j]^=v[j-h];
 const q=v.subarray(d),odd=[];for(let i=0;i<q.length;i++)if(q[i])odd.push(i);odd.push(q.length);
 const init=odd[0],I=[];
 let best=0,last=-1;
 for(let k=0;k+1<odd.length;k++){const a=odd[k],L=odd[k+1]-a;if(L<=best)continue;
  for(let i=best;i<L;i++){let x=Math.max(i,init),y=i+a;if(x===last)continue;last=x;I.push([x,y]);}
  best=L;
 }
 return {n,d,init,I};
}
function dec(x,I,a){return x.slice(0,a).every(v=>!v)&&x[a]===1&&I.every(([l,r])=>x.slice(l,r+1).some(Boolean));}
function G(I){let ans=[];for(let i=0;i<I.length;){let j=i+1;while(j<I.length&&I[j][0]<=I[i][1])j++;ans.push(I.slice(i,j));i=j;}return ans;}
function adapt(x,I,a){
 let calls=0;
 function sum(l,r){++calls;return x.slice(l,r+1).reduce((a,b)=>a+b,0);}
 if((a&&sum(0,a-1)!==0)||sum(a,a)!==1)return [false,calls];
 for(const C of G(I)){
  const n=C.length;
  if(n<=Math.ceil(Math.log2(n+1))+1){
   for(const [l,r] of C)if(!sum(l,r))return [false,calls];
   continue;
  }
  const r=C[0][1];
  let l=0,h=n;
  while(l<h){
   const m=Math.ceil((l+h)/2);
   if(sum(C[m-1][0],r))l=m;else h=m-1;
  }
  if(l<n&&!sum(r+1,C[l][1]))return [false,calls];
 }
 return [true,calls];
}
function narrower(n,a,I,budget){
 const X=Array.from({length:1<<n},(_,i)=>Array.from({length:n},(_,j)=>i>>j&1)), O=X.map(x=>dec(x,I,a));
 const Q=[];for(let l=0;l<n;l++)for(let r=l;r<n;r++)Q.push(X.map(x=>x.slice(l,r+1).reduce((p,q)=>p+q,0)));
 function f(start,B){
  if(B.length===budget){
   let S=new Map();
   for(let k=0;k<X.length;k++){const m=B.map(j=>Q[j][k]).join(',');if(S.has(m)&&S.get(m)!==O[k])return false;S.set(m,O[k]);}
   return true;
  }
  for(let j=start;j<Q.length;j++)if(f(j+1,[...B,j]))return true;
  return false;
 }
 return f(0,[]);
}
for(const [a,I] of [[0,[[1,2],[2,3]]],[1,[[2,4],[3,5]]],[1,[[3,4],[4,5]]]]){
 const n=I.at(-1)[1]+1, optimum=I.length+1+(a>0);
 if(narrower(n,a,I,optimum-1)||!narrower(n,a,I,optimum))throw Error("fixed");
 let best=0;
 for(let v=0;v<1<<n;v++){const x=Array.from({length:n},(_,j)=>(v>>j)&1),[b,c]=adapt(x,I,a);if(b!==dec(x,I,a))throw Error("adaptive");best=Math.max(best,c);}
 console.log({n,a,I,optimum,best});
}
for(let v=0;v<1<<13;v++){
 const I=Array.from({length:6},(_,i)=>[i+1,i+7]);const x=Array.from({length:13},(_,j)=>v>>j&1);
 const [b,c]=adapt(x,I,0);if(b!==dec(x,I,0)||c>5)throw Error("search");
}
for (const [n,d] of [[10000,56],[100000,92],[1000000,141],[2000000,161],[8000000,171]]) {
 const {init,I}=wall(n,d);
 if(I[0][0]!==init||I[0][1]!==init)throw Error("singleton");
 const groups=G(I.slice(1)).map(x=>x.length);
 const adaptive=1+(init>0)+groups.reduce((k,g)=>k+Math.min(g,Math.ceil(Math.log2(g+1))+1),0);
 if(n===2000000&&(I.length!==20||init!==5||groups.length!==1||adaptive!==8))throw Error("two million");
 console.log({n,d,init,groups,fixed:I.length+(init>0),adaptive});
}
~~~

## Follow-up: normalize the initial obligations separately

[Kaczynski’s normalized-success-bit model](https://github.com/eliottcassidy2000/math/blob/07fc972006a104251abe0342a43ee25607e1ea80/research/gilbreath-cap-six-interval-sum-cut-budget.md) reverses the bit convention on the initial forced-zero prefix alone, before making interval queries. This changes the admissible raw coefficients on intervals crossing its boundary. In that model the initial run and singleton are all required successes, so **one** count tests all six on the two-million chart and both leading bits on the eight-million chart. The fixed price is 20 at two million and [24 at eight million](https://github.com/eliottcassidy2000/math/blob/2d2a541afba5017d20c8f6988d9a79b331213d98/research/gilbreath-eight-million-24-fixed-counts-sharp.md). The 21 in this note remains exact for the single everywhere-separator normalization. The adaptive search is on residual intervals, so the same upfront compression gives upper bounds **seven** and **nine** respectively in the normalized-success-bit model.
