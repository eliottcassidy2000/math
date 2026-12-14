# Pinned sheet range: one orientation attains both best endpoints

The [pinned sheet interval criterion](https://github.com/eliottcassidy2000/math/blob/406ef4c968abcbb9d4a16c79867c972c6eb18eb0/research/gilbreath_pinned_sheet_price_exact_lower_envelope_20261214.md) tests a proposed window by cuts. There is no need to scan pairs of endpoints. The highest achievable floor **L** and the lowest achievable ceiling **U**, found separately, are attained by **one** orientation. The exact minimum range is U−L, and a window [A,B] works exactly when A≤L and B≥U. In the symbolic Lucas price formula this gives 2^(t−1)(t²−t+(U−L)/2). This is not a prime-wall estimate.

## Four parity-corrected cut ratios

Let p_i be the fixed signed imbalance at i, f_i its free degree, and c(S) the number of free edges leaving S. Each output s_i has parity ε_i=(p_i+f_i) mod 2. Let w_a(S) count the vertices of S with ε_i≠a for a=0,1. Use all nonempty S, including the whole vertex set. Define
```
F_a = min_S (p(S)+c(S)−w_a(S)) / |S|,
C_a = max_S (p(S)−c(S)+w_a(S)) / |S|.
L = max_a floor_to_parity_a(F_a),
U = min_a ceil_to_parity_a(C_a).
```
For a proposed floor A of parity a, the least eligible value at i is A+1[ε_i≠a]. The maximum possible sum on S is p(S)+c(S): internal arrows cancel, and crossing arrows can all leave S. Thus the lower cut inequalities are exactly A≤F_a. For a proposed ceiling B the greatest eligible value is B−1[ε_i≠a]. Comparing with the minimum p(S)−c(S) gives B≥C_a. These are simultaneous cut constraints, not independent tests on vertices.

## Why the extrema glue

Convert lower and upper signed values to free-tail quotas by s_i=p_i+2t_i−f_i as in the interval criterion. Before clipping the quotas, the two cut inequalities above are exactly the lower and upper tail-count inequalities there. Clipping does not lose any cut: on the lower side take T⊆S of the vertices having *positive* lower quotas and use the inequality on T. The number of free edges touching S is at least that touching T. On the upper side delete vertices whose upper quotas exceed f_i, use the bound on the remaining vertices, and restore each deleted vertex with capacity f_i; it restores at most f_i internal edges. Singleton cuts ensure the unclipped lower quota is at most f_i and the unclipped upper quota is nonnegative. Thus the clipped inequalities hold.

For one-sided problems use unrestricted capacity on the other side, proving that L,U are indeed the separate extrema. The signed sum is zero, so L≤0≤U. If L=U then both are zero; the orientation attaining floor zero necessarily has all entries zero. Otherwise U−L≥1, so [L,U] contains both parities. The local lower and upper quotas are therefore compatible, and the joint interval theorem applies with the clipped cut inequalities just proved. Its tail-transfer proof constructs the common optimizer starting with any ceiling-optimal orientation. No minimum-range stage can force a sacrifice in either endpoint.

The two-parity formulas can also be evaluated with cut oracles rather than subset enumeration: for a trial A minimize c(S)+p(S)−w_a(S)−A|S|, allowing the empty set with value zero. Cut size plus a modular vertex weight is an s–t min-cut objective, using an offset for negative weights. The ceiling oracle changes p(S) to −p(S) and A to −B. A negative minimum witnesses infeasibility. Monotone searches over the two parity classes per endpoint suffice; there is no two-dimensional interval search.

In the original two-triangle bridge example the endpoints are L=−2 and U=2. The isolated seventh label does not remove the obstruction. Compare [the top-price source/sink rule](https://github.com/eliottcassidy2000/abstract-structures/blob/324786edb784326cc7ac922e955def036a11c962/cards/marked-ray-escape/lucas-fixed-support-upper-extremes.md): that problem takes the most spread-out orientation rather than finding a common tight window. Neither phenomenon says that every intermediate price occurs.

## Exact replay

All simple pinned/free/absent graphs on two through four vertices, and 3,400 deterministic samples on five through eight vertices. Brute force verifies both separate optima, their common attainment, and the exact minimum range in all 7,564 cases.

```js
function audit(n,T) {
 const F=[], p=Array(n).fill(0),d=p.slice();let q=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const s=T[q++];if(s===1){F.push([i,j]);d[i]++;d[j]++}
  else if(s===2||s===3){p[i]+=s===2?1:-1;p[j]-=s===2?1:-1}
 }
 let L=-Infinity,U=Infinity;
 for(let a=0;a<2;a++){
  let lo=Infinity,hi=-Infinity;
  for(let S=1;S<(1<<n);S++){
   let k=0,h=0,w=0,c=0;
   for(let i=0;i<n;i++)if(S>>i&1){k++;h+=p[i];w+=((p[i]+d[i]-a)&1)}
   for(const [i,j] of F)c+=((S>>i)^(S>>j))&1;
   lo=Math.min(lo,(h+c-w)/k);hi=Math.max(hi,(h-c+w)/k);
  }
  L=Math.max(L,a+2*Math.floor((lo-a)/2));U=Math.min(U,a+2*Math.ceil((hi-a)/2));
 }
 let l=-Infinity,u=Infinity,R=Infinity,exists=false;
 for(let w=0;w<(1<<F.length);w++){
  const s=p.slice();
  for(let k=0;k<F.length;k++){const [i,j]=F[k],z=w>>k&1?1:-1;s[i]+=z;s[j]-=z}
  const a=Math.min(...s),b=Math.max(...s);
  l=Math.max(l,a);u=Math.min(u,b);R=Math.min(R,b-a);
  if(a===L&&b===U)exists=true;
 }
 if(l!==L||u!==U||R!==U-L||!exists)throw Error(JSON.stringify({p,F,l,u,R,L,U}));
}
let tests=0,seed=909;const r=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let n=2;n<=4;n++){const len=n*(n-1)/2;for(let x=0;x<4**len;x++){audit(n,Array.from({length:len},(_,i)=>x>>(2*i)&3));tests++}}
for(let n=5;n<=8;n++){const len=n*(n-1)/2;for(let j=0;j<850;j++){audit(n,Array.from({length:len},()=>r()>>>30));tests++}}
console.log(tests);
```
