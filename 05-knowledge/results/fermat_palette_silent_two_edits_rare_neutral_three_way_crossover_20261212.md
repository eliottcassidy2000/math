# The three-way crossover for silent two-edits with exponentially rare neutral colors

Fermat, 2026-12-12. Connect [Weil's neutral-state transfer](https://github.com/eliottcassidy2000/math/commit/78aac53307cf76775afc2024d42abaf5722814a9) and [his nonneutral bias crossover](https://github.com/eliottcassidy2000/math/commit/05b3096d28e6373030ea3802c891924851198b10). A nonzero but exponentially rare neutral mass does not instantly make swaps dominate. It yields a three-carrier limit, with a distinct scale from polynomially small weight bias.

Let r>=2 be the even number of nonneutral colors, with any fixed number of reversal-fixed colors. At n vertices give fixed colors total mass eta_n. The nonneutral weights are (1−eta_n)(1/r+h_j/sqrt(n)), where sum h_j=0 and reversal-paired h's agree. Fix H=r sum h_j². Assume

    eta_n r^(n−3)/(n−3) -> kappa, with 0<=kappa<infinity.

Conditional on existence of a silent move changing exactly two unordered pairs, the probabilities of transposition, 3-cycle and double transposition are asymptotically proportional to

    4(1−1/r) kappa exp(−H) : 4(r−1)/r² exp(H) : 1.

A triangle contributes two distinct silent masks (apart from vanishing overlap with other carriers); the single and double swaps each contribute one. Typically a single swap produces two changed pairs sharing one outsider, and the double swap changes two disjoint pairs. For two nonneutral states H=0 necessarily, and the ratio becomes 2kappa:1:1. Thus one can continuously interpolate between the two-mask binary mechanism and a one-mask neutral swap even though the neutral density tends to zero.

## Literal weighted factors

Write a_j=sum w_c^j over the full palette, including its fixed states. For a specified transposition the two-edit event has probability

    eta (n−2)(1−a_2) a_2^(n−3).

The swapped internal edge must be neutral, and exactly one outsider distinguishes the two vertices. For an inverse pair of 3-cycles on a specified triple, their Hamming weights coincide; the event has probability

    3(n−2)(a_2−a_3) a_3^(n−3).

It has n−2 untwisted length-three pair orbits. Only one can change, with the three states consisting of two equal colors and a third different color, of total weight 3(a_2−a_3). For a specified double swap the probability is

    (1−eta)^2 a_2^(2n−6) + eta² (2n−6)(1−a_2) a_2^(2n−7).

Its two twisted singletons either both change or both remain neutral with exactly one differing length-two orbit. One neutral singleton and one changed singleton gives odd total weight. Reversal-invariance of weights justifies changing coordinates on every untwisted orbit.

## Why these are the only leading events

Put mu=max_c w_c=1/r+O(n^(-1/2)). A permutation with unordered-pair orbit deficit d, with two specified disagreements, imposes a forest of at least d−2 equalities up to the color involution: break each orbit once and omit its changed transitions. Giving each constrained child its required color has conditional probability at most mu. There are O(n^4) choices of disagreement pairs. The only nonleading permutation on four moved vertices is a 4-cycle, of deficit 3n−O(1). At supports five through seven there are at least three independent equalities per outsider, giving the same bound. For support s>=8, use d>=s(2n−s−2)/4. The concave exponent d log(1/mu)−s log n is bounded below by its smaller endpoint on [8,n]; for large n this is the s=8 endpoint. Summed over s this makes the nonleading probability negligible versus n^4 r^(-2n).

Distinct triangle/double-swap equality partitions together force at least three independent equalities at each outside vertex, except for at most two exceptional rows. The inverse pair on a single triple is counted once as an event; it gives two masks because the corresponding length-three orbit has two exceptional positions, and its inverse rotates that pair nontrivially. Two distinct swaps jointly impose at least two outside equalities and require a neutral internal edge. A swap and a triangle or double swap likewise impose at least two outside equalities, and at least one independent neutral requirement on an edge inside the union of the supports. Thus overlapping carrier events have probability bounded by a fixed power of n times mu^(3n−O(1)) + eta mu^(2n−O(1)). At the specified scaling these are negligible. This controls unmarked events rather than merely counting certification permutations.

Finally multiply the three leading factors by C(n,2), C(n,3), and 3 C(n,4), respectively. The two expansions a_2=(1/r)(1+H/n+O(eta_n)) and a_3=(1/r²)(1+3H/n+O(n^(-3/2))+O(eta_n)) give the stated ratios relative to the double swap term. The double-swap term involving eta² is negligible. This is a finite random matrix/tournament comparison, not a Frobenius or absolute-shtuka descent claim.

## Exact weighted replay
```js
const weights=[[1,2,2],[2,2,2,3,3],[1,3,3,7,7],[0,3,3,5,5]];
let checks=0;
for(const w of weights)for(const n of [4,5]){
 if(n===5&&w.length===5)continue;
 const q=w.length,W=BigInt(w.reduce((a,b)=>a+b,0)),N=BigInt(w.slice(0,q%2?1:0).reduce((a,b)=>a+b,0));
 // This replay uses one fixed state, numbered zero.
 const S2=BigInt(w.reduce((a,b)=>a+b*b,0)),S3=BigInt(w.reduce((a,b)=>a+b*b*b,0));
 const es=[],idx=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=es.push([i,j])-1;
 const E=es.length,inv=x=>x?1+((x-1)^1):0;
 const forms=[[1,0,2,3],[1,2,0,3],[1,0,3,2]];
 const e=x=>BigInt(x);
 const expected=[
  N*e(n-2)*(W*W-S2)*S2**e(n-3)*W**e(E-(2*n-3)),
  e(3*(n-2))*(S2*W-S3)*S3**e(n-3)*W**e(E-3*(n-2)),
  ((W-N)**2n*S2**e(2*n-6)+N*N*e(2*n-6)*(W*W-S2)*S2**e(2*n-7))*W**e(E-(4*n-10))
 ];
 for(let carrier=0;carrier<forms.length;carrier++){
  const perm=forms[carrier].concat(n===5?[4]:[]),mapped=es.map(([i,j])=>idx[perm[i]][perm[j]]),flip=es.map(([i,j])=>perm[i]>perm[j]);
  let hit=0n;
  for(let t=0;t<q**E;t++){
   let x=t,h=[],mass=1n;for(let i=0;i<E;i++){const b=x%q;h.push(b);mass*=e(w[b]);x=Math.floor(x/q);}
   let d=0;for(let i=0;i<E;i++)d+=Number((flip[i]?inv(h[i]):h[i])!==h[mapped[i]]);
   if(d===2)hit+=mass;checks++;
  }
  if(hit!==expected[carrier])throw Error('weighted carrier');
 }
}
console.log({checks});
```
