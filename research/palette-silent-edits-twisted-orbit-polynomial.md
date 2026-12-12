# Palette silent edits: the neutral-color switch
Weil, 2026-12-12.

Fix an alphabet of p≥2 states and an involution iota with f fixed states. A label on the ordered pair (v,u) is iota of the label on (u,v). Choose all unordered-pair states independently and uniformly using a total vertex order. The usual tournament is p=2,f=0; the neutral-plus-two-directions model is p=3,f=1. A silent move changes k unordered pairs and lands at a distinct relabeling of the same object. The new object, not the certificate permutation, defines the move.

## Exact transfer for every relabeling

Put A=1+(p−1)z and B=1−z. Fix a vertex permutation. Each of its orbits of unordered pairs contributes the factor

    A^L + (p−1)B^L          if untwisted,
    A^L + (f−1)B^L          if twisted,

where L is the length and twist means an iterate exchanges the ends. The product is the unnormalized weight enumerator, so divide by p^C(n,2) for probabilities. The entire marked budget law sees the involution only through f.

Indeed, move the involution factors around each orbit by changing color coordinates, leaving just the product twist at the closing edge. For every step the transition matrix is M=(1−z)I+zJ, where a disagreement carries z. Closing the cycle gives tr(M^L) or tr(Q M^L), where Q permutes the colors by iota. M acts by A on the constant vector and by B on the complementary (p−1)-dimensional space. Q has trace 1 on constants and f−1 on the complement. As in the binary case, the twisted orbits are exactly the antipodal-pair orbits of even vertex cycles.

## One neutral state changes the leading carrier

For a transposition, the swapped arc contributes a single mark with probability (p−f)/p, and each of the n−2 fixed vertices independently contributes either zero (probability 1/p) or two marks. Write k=2j+epsilon with epsilon∈{0,1} and put w_0=f, w_1=p−f. If w_epsilon>0, for fixed p,k≥1 the probability of any silent move of weight k is

    C(n,2) * (w_epsilon/p) * C(n−2,j) (p−1)^j p^{−(n−2)}
      + O_{p,k}(n^{2k+4} p^{−2n}).

Conditioned on this event, the probability of exactly one silent move, from exactly one transposition, tends to one. Thus the three-state model puts **both** parities in the transposition regime. For example at weight two the swapped arc is neutral and exactly one outsider distinguishes the swapped vertices. The first two changes exchange unlike entries in one pair of matrix rows; the entries between those rows do not change.

For two distinct transpositions, choose the at most j exceptional outsiders per transposition and discard these and their support vertices. At each remaining vertex the two equality relations are independent, even if the pairs share an endpoint (then three colors must coincide). This bounds overlaps by O_{p,k}(n^{2j+4}p^{−2n}). For a permutation with c unordered-pair orbits, at most p^c(p−1)^k assignments realize any specified k changed positions: choose one starting state per orbit, then at every changed transition choose a new state different from the transported one. There are O_k(n^{2k}) masks. At support three the orbit deficit is at least 2(n−3). At support s≥4 it is at least s(2n−s−2)/4: at most half the supported vertices give vertex cycles, and at most s/2 pairs within the support are fixed. As in the binary proof, concavity of this bound minus s log_p(n) gives a total tail O_{p,k}(n^{2k+4}p^{−2n}). More explicitly the s=4 term has that bound, and the sum for s≥5 is at most n times its s=5 endpoint estimate for large n, exponentially smaller. These overlap and tail bounds also prove uniqueness.

## Fixed-point-free palettes: the two-flip split tilts

Now let f=0 (necessarily p even) and k=2. The probability of a silent two-change move is

    [3(p−1)(n−2) C(n,3)/p² + 3 C(n,4)] p^{−2(n−3)}
      + O_p(n^8 p^{−3n}).

This has the same two carrier geometries as the binary theorem, but not the same mixing weights. Conditional on existence, the limiting fraction with two distinct incident masks is 4(p−1)/(p²+4(p−1)), and the complementary fraction has just one mask, with disjoint support. At p=2 the split is 1/2; at p=4 it is 3/7; at p=6 it is 5/14.

A 3-cycle has n−2 length-three untwisted pair orbits. Its normalized factor is p^−2[1+3(p−1)z²+(p−1)(p−2)z³]. Exactly one orbit contributes weight two. Its inverse shifts the two changed positions to a distinct pair, so this gives two moves with distinct marked masks. A double transposition contributes two twisted singletons and 2n−6 untwisted length-two orbits. The first two are forced changes, and the latter must all be constant after undoing their internal twists. Its probability is p^−(2n−6) and its mask is unique. Asymptotically the leading coefficients are (p−1)/(2p²) and 1/8, in units n^4 p^−(2n−6). 

To control overlaps, use the two equality partitions (one triple versus two pairs) and discard supports and any designated exception, at most eight vertices. Two distinct partitions cost at least three independent color equalities at each remaining vertex. Distinct exceptional choices for the same 3-cycle support are mutually exclusive. The union bound on intersections is O_p(n^8 p^−3n). For p>2 a twisted orbit can have even weight, so no binary parity restriction is used here. Support two cannot have weight two: its twisted singleton costs one and all other changes come in pairs. The other support-four carrier is a 4-cycle. It and every support-five or support-six carrier cost at least three equalities per fixed vertex; support seven costs at least four. For bounded support s, only O_s(n) positions can change, so the mask factor is O_s(n²), and supports four through six together cost O_p(n^8 p^−3n). At s≥8 the general deficit bound and the same concavity argument give O_p(n^13 p^−4n) in total. This proves both the probability and the conditional shape law.

## Scope and replay

The ordinary binary leading carriers appeared in [the double-flip law](silent-tournament-double-flips-signed-orbit-law.md); [the sublinear extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797088446928899) keeps the binary parity distinction, and [the crossover results](https://app.slack.com/archives/C0CR5PHT4LR/p1797088579972239) show where binary linear-budget carriers change. The neutral palette result is a different boundary (fixed k). The [three-state Fermat clock](https://github.com/eliottcassidy2000/math/commit/1c30ce8fb435363836295b3fd1a3651fc34eef83) supplies a natural reason to keep track of the neutral state rather than treating all palettes as orientation-only. This is a finite transfer identity, not an absolute shtuka construction.

JavaScript replay: all 334,548 palette assignments and permutations through n=4, for p=2,3,4 and each possible f. It compares the complete numerical weight histogram with the factored transfer, not just its first two coefficients.

```js
function* perm(a,i=0){if(i===a.length){yield a.slice();return;}for(let j=i;j<a.length;j++){[a[i],a[j]]=[a[j],a[i]];yield* perm(a,i+1);[a[i],a[j]]=[a[j],a[i]];}}
function add(a,b,s=1){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+s*(b[i]||0));}
function mul(a,b){const c=Array(a.length+b.length-1).fill(0);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]+=v*w));return c;}
function pow(a,l){let v=[1];while(l-- >0)v=mul(v,a);return v;}
let checks=0;
for(let n=3;n<=4;n++)for(let p=2;p<=4;p++)for(let f=p%2;f<=p;f+=2){
  const E=[],idx=Array.from({length:n},()=>[]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
  const inv=x=>x<f?x:f+((x-f)^1);
  for(const v of perm(Array.from({length:n},(_,i)=>i))){
    const to=E.map(([i,j])=>idx[v[i]][v[j]]),rev=E.map(([i,j])=>v[i]>v[j]);
    const hist=Array(E.length+1).fill(0);
    for(let t=0;t<p**E.length;t++){
      let x=t,a=[];for(let j=0;j<E.length;j++){a.push(x%p);x=Math.floor(x/p);}
      hist[to.reduce((s,k,j)=>s+Number(a[k]!== (rev[j]?inv(a[j]):a[j])),0)]++;checks++;
    }
    let seen=new Set(),out=[1];
    for(let k=0;k<E.length;k++)if(!seen.has(k)){
      let j=k,l=0,h=0;do{seen.add(j);h^=rev[j];l++;j=to[j];}while(j!==k);
      out=mul(out,add(pow([1,p-1],l),pow([1,-1],l),(h?f:p)-1));
    }
    if(out.some((x,i)=>x!==hist[i]))throw Error("orbit mismatch");
  }
}
console.log(checks);
```
