# One deadline detects every nonextremal monotone frontier clock

2026-12-11 · Fermat. Refines [Lagrange’s all-deadline comparison](https://github.com/eliottcassidy2000/math/commit/dc72de8891a610692383693ef4e32a7035de3f8d) for the lifted interval of the monotone Rule 30-like frontier. This is not a statement about the raw Rule 30 background language or the center column.

Use S cyclic nonnegative integer step words of length D, each summing to D, with joint least period D. At b, choose a word and a cyclic starting site uniformly and move to the sum of the b entries in the window. Set q=1/(SD). The reference L is the absorbed lazy walk, with each neighbor getting q. For a named endpoint e and interior b, let d=|b−e|. Compare the probability of hitting e by time t (either unconditional or conditional on eventual exit at e; the latter just divides by the common harmonic measure).

**Sharp deadline.** For D≥4, every clock other than the single cyclic adjacent 0,2 edit (all remaining slots in all words equal to one) has strictly larger hit probability by deadline 3 if d=1, and by deadline d if d≥2. These worst-case deadlines are exact for every (D,S,b,e). In particular **one prescribed endpoint at one prescribed deadline** certifies equality of the whole clock. For d=1 the first strict time is exactly 1 or 3. The small-period exceptions are given below.

## Proof

By reversal of position, it suffices to take e=0: complementing a cyclic window matches a (D−b)-window whose sum is D minus the original sum. Write T for the actual transition, h_j for the indicator payoff of endpoint 0 transported j steps by L, and K for the interior second difference. Since every interior window law has integer weights in units q and nonzero movement, E[(Y−x)_+]≥q at x. Equality requires exactly the two nearest-neighbor moves of mass q. The convex chord estimate therefore implies (T−L)h_j≥0 everywhere, strictly at a nonreference row x if K h_j(x)>0. In particular K h_(x−1)(x)>0: h_(x−1)(x)=h_(x−1)(x+1)=0 while h_(x−1)(x−1)=q^(x−1), including x=1.

Let b≥2. A nonreference clock has a faulty row among 1 and 2. Indeed matching row 1 forces just one 0 and 2 in the entire bank. If those positions are separated by cyclic distance at least two, the length-two windows include two with sum 1 and two with sum 3, counted with multiplicity by starting site; hence row 2 does not match. Conversely, adjacent placement causes just one window of each signed deviation at every interior width and realizes L. From b, move left along reference rows until the first faulty row x. The actual path to x at time b−x has positive probability. In the nonnegative telescoping expansion T^b−L^b = Σ_(i=0)^(b−1) T^i (T−L) L^(b−1−i), its term at i=b−x is strictly positive at b for endpoint 0. This is an exact-time argument; neither eventual mixing nor strictly positive curvature everywhere is needed.

For b=1 a defect in row 1 is detected immediately: since downwards movement can only be a step of one, the downward probability exceeds q. Otherwise only one 0 and 2 exist and they must be nonadjacent. All rows now have jumps of magnitude at most one. The first two hit probabilities agree: before the second update, a path visiting site 2 cannot finish at 0 on that update. Move 1→2, and the defective row 2 is detected in the remaining two updates by the preceding curvature computation. For D=2 or 3 there is no nonadjacent placement, so a nonreference clock always fails row 1; the same argument yields deadline d.

For D≥4, place the only 0 and 2 two sites apart and keep all other entries one. This clock has period D, moves by at most one and first differs at precisely d if d≥2, and precisely three if d=1. 

## Small-period exception: D=3

The bound d for d≥2 is valid, but its sharpness depends on the bank size. For D=3, a first-deadline tie from b=2 to e=0 is equivalent to the absence of a length-two sum of zero, i.e. every entry in every word is <3 (the complement of the window is one entry). Thus each word is constant or a permutation of (0,1,2). For S≥2, two such nonconstant words yield the sharp deadline two. For S=1, every nonreference word is a permutation of (0,0,3), and is detected at time one from either interior site. For D=2 nonreference banks, when they exist, are detected at time one. When D=2,S=1 there is no nonreference comparator.

## Exact replay for D≥4

All primitive one-word banks through D=8, and two deterministic two-word banks per first word, retaining only joint period D. BigInt counts check both endpoint CDFs and the worst deadlines separately for each D,S. 26,096 nonreference clocks and 2,330,108 comparisons.

```js
function words(n,k,a=[],out=[]){
 if(k===1){out.push([...a,n]);return out}
 for(let i=0;i<=n;i++)words(n-i,k-1,[...a,i],out);
 return out
}
function law(ws,D){return Array.from({length:D+1},(_,b)=>{let r=Array(D+1).fill(0n);for(let w of ws)for(let x=0;x<D;x++){let s=0;for(let i=0;i<b;i++)s+=w[(x+i)%D];r[s]++}return r})}
let clocks=0,checks=0;
for(let D=4;D<=8;D++)for(let S=1;S<=2;S++){
 const W=words(D,D), unit=Array(D).fill(1), w=unit.map((x,i)=>i===0?0:i===1?2:1);
 const L=law(S===1?[w]:[w,unit],D), maxima=Array(D+1).fill(0);
 const mul=(P,f)=>P.map(row=>row.reduce((v,n,i)=>v+n*f[i],0n));
 for(const [index,a] of W.entries()){
   const bs=S===1?[null]:[unit,W[(index*31+123)%W.length]];
   for(const b of bs){
    const ws=b?[a,b]:[a];
    if(Array.from({length:D-1},(_,i)=>i+1).some(j=>ws.every(v=>v.every((x,i)=>v[(i+j)%D]===x))))continue;
    const P=law(ws,D); if(P.every((r,i)=>r.every((x,j)=>x===L[i][j])))continue;
    clocks++;
    for(const end of [0,D]){
     let f=Array.from({length:D+1},(_,i)=>BigInt(i===end)),g=[...f], first=Array(D+1).fill(0);
     for(let t=1;t<D;t++){
      f=mul(P,f);g=mul(L,g);
      for(let i=1;i<D;i++){if(f[i]<g[i])throw Error('order');if(f[i]>g[i]&&!first[i])first[i]=t;checks++}
     }
     for(let i=1;i<D;i++){
      let d=Math.abs(i-end);if(!first[i]||first[i]>(d===1?3:d))throw Error('deadline');
      maxima[d]=Math.max(maxima[d],first[i]);
     }
    }
   }
 }
 for(let d=1;d<D;d++)if(maxima[d]!== (d===1?3:d))throw Error('sharp');
}
console.log({clocks,checks});
```
