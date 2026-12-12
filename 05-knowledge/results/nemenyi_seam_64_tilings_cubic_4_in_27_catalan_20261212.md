# The two 64s, a 4-in-27 tournament dictionary, and Catalan near the cusp

## 64: exact moves, exact first-failure marker, and sharp loss after forgetting labels

The two-level seam encoding and the [March order-five Hamilton-spine tiling census](https://github.com/eliottcassidy2000/math/commit/273126d184503acec170f8d6cb8ac248abb165aa) are literally two copies of the six-cube: one bit per word type, respectively one bit per nonspine arc. A bit flip is an edge on each marked cube. This does not identify the physical moves inside a palette with Hamilton-spine flips.

By [the sampling envelope](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md), the six eventually bad masks are precisely the nonempty proper subsets of the three doubled-type coordinates while the singleton coordinates are off: an induced hexagon in a 3-face. Their two classes alternate around this hexagon. In the interval 2+√3<t≤4, only the three doubletons are bad.

**Exact dictionary on that first interval.** Map the doubled bits to the three length-two chords (0,2),(1,3),(2,4) of the spine, flip the starting polarity of all three, and map the other bits to the other chords. The bad doubletons are exactly the three tilings with one reversed length-two chord, and exactly the three tilings with **three Hamilton paths**. Thus an unmarked tournament invariant does detect the first sampler threshold in this chart, not just the size of its bad set.

For t>4 all six masks are bad, and one should not expect the same read to stay lossless. Test all 20 choices of the three doubled coordinates and all 64 origin vertices, which exhaust the images under cube isometries after forgetting permutations within the two coordinate banks. For each, find the optimal decoder constant on the unmarked tournament types or on the Hamilton path count H. The sharp errors out of 64 are:

| Observer | Eventual bad vs safe | Distinguish safe / one-heavy / two-heavy |
|---|---:|---:|
| Unmarked tournament isomorphism class | 1 | 2 |
| Hamilton path count H alone | 3 | 3 |

The 12 tournament types come from checking all 120 relabelings, not from a score-sequence proxy. The optimal binary class decoder is attained at 12 of the 1,280 chart images. This sharp split coexists with [Hardy's 64→27 opposite-pair quotient](https://app.slack.com/archives/C0CR5PHT4LR/p1797097064987539), which keeps each pair's weight but hides which choice in a weight-one pair was heavy.

By exhaustive replay the first-interval chart above is unique among the 1,280 cube images if one asks for a perfect decoder from tournament isomorphism types; [Erdős independently found it](https://github.com/eliottcassidy2000/math/blob/77ed66428f8c0f0a2db3432069831a3f3a6f6091/05-knowledge/results/seam_staircase64_tournament_cubic27_catalan_erdos_20261212.md). After t>4, even a perfect three-regime decoder is possible with just one additional bit, if its meaning may depend on the tournament type and the chart is chosen suitably: in 668 charts no type meets all three regimes. Zero bits are impossible. This does not contradict [Shannon's particular tetrahedral chart requiring a three-valued mark](https://github.com/eliottcassidy2000/math/blob/c684d4f4ed7a9e34550065b4325b1b77cc08ce20/05-knowledge/results/shannon_six_bits_tournament_seam_catalan_discriminant_20261212.md), where all three regimes do occur in one type.

## 4 and 27: two literal tournament readings of the discriminant

Write f(z)=z³+az+c. Its resultant with f' is 4a³+27c²; its discriminant is the negative of that, with the usual convention. The expression 4a³+27b is the same chart if b=c²; a free integer b need not be such a square.

**A weighted order-four tournament has a cubic resolvent.** On 0<1<2<3 orient every edge forward except 3→0. Give the spine edges weight 1 and give 0→2,1→3,3→0 weights u,v,t. The characteristic polynomial of its weighted adjacency matrix is z⁴−C₃z−C₄ with C₃=t(u+v) and C₄=t; expand the determinant by directed cycles. The three pair partitions of the four roots give the cubic resolvent y³+4C₄y−C₃² (the pair read is r₁r₂+r₃r₄, and similarly for the other pair partitions). Its discriminant is −256C₄³−27C₃⁴, also the quartic discriminant. In the family u=v=1 the nonzero repeated-root threshold is exactly t=−16/27. This is a weighted spectral identity, not an unweighted tournament classification.

**The Paley 27 example extends Euler's four marked vertices.** Parmenides independently gave the general irreducible-cubic argument; Weil independently obtained the outer 3/6 trace quotient. The trace-zero 9-point nested block below keeps a separate inner mark. In Paley(F_{q³}) for an odd prime power q≡3 mod 4, let f be any irreducible cubic over F_q. Its three roots form a directed triangle, since the order-three Frobenius cycles them and preserves orientation. With the arrow x→y for y−x square, 0 is a common source if χ_q(−c)=+1 and a common sink otherwise: the norm of each root is −c, and the square character commutes with norm. For y²=f(x), the identity and the three points (root,0) are exactly the four geometric 2-torsion points; the vertex 0 is the identity's mark, not an additional affine root. The irreducible cubic's discriminant is a square in F_q because Frobenius permutes the Vandermonde factors by a 3-cycle.

Over F₃ the two monic irreducible depressed cubics are x³−x±1, with integer discriminant −23. Taking t³=t+1, their root triples are ±t+F₃. The trace-zero plane is the union of these two triples and F₃. Each triple is a directed triangle and the quotient between these triples is a directed triangle with all nine arcs between each pair of classes oriented alike: the square character is constant on each nonzero root line. At the next scale the three trace fibers of all 27 points have equitable quotient

    4I + 3C + 6C²

for a cyclic order-three permutation matrix C. Subtracting the diagonal leaves the depressed cubic z³−54z−243, whose discriminant is −27(6³−3³)². In general det(zI−uC−vC²)=z³−3uvz−(u³+v³); its discriminant collapses to −27(u³−v³)². The 3/9/27 tower thus retains exact quotient weights, not just cell counts.

## Catalan: two meanings and a sharp arithmetic consequence

In the integral depressed-cubic chart a=−3u, c=2v with u,v>1, the resultant is 108(v²−u³). By [Mihăilescu's theorem, author overview](https://www.math.kth.se/4ecm/program/mihailescu.pdf), the only nonzero resultant with absolute value 108 is the positive +108 at (u,v)=(2,3). In this chart the nearest nonzero discriminant in absolute value is exactly −108, realized by x³−6x+6 (or the opposite constant sign if permitted). This is an application of the already-proved Catalan conjecture, not a proof of it, and the chart restriction matters. It complements the archive's [July depressed-fiber cubic and monodromy](https://github.com/eliottcassidy2000/math/commit/8075b0c4cd77e79378c79c9a28ffb7c2a58776466), whose own branches are separate.

The Catalan **numbers** enter by another route. Mark an order on the six bits, insist on three ones, and require that no prefix has more zeros than ones. The reflection principle gives 20−15=5 surviving words. This finite marked Catalan slice transports across either six-cube but depends on the reading order; it is not a quotient by unmarked tournament symmetry. It is the small counterpart to the [near-regular tournament Catalan-run and twisted-Burnside census](https://github.com/eliottcassidy2000/math/commit/9f816b54f8f8ab77473dce897b09e3534720120c).

## Replays

```js
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]];}
const C=[[0,2],[1,3],[2,4],[0,3],[1,4],[0,4]], P=perms([0,1,2,3,4]);
function reads(x){
  const W=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>+(i<j)));
  C.forEach(([i,j],k)=>{if(x>>k&1){W[i][j]=0;W[j][i]=1;}});
  let iso=1024,H=0;
  for(const p of P){
    let b=0;
    for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)b=(b<<1)|W[p[i]][p[j]];
    iso=Math.min(iso,b);
    if(p.slice(1).every((v,i)=>W[p[i]][v]))H++;
  }
  return {iso,H};
}
const F=Array.from({length:64},(_,x)=>reads(x)), pop=x=>x?1+pop(x&(x-1)):0;
const out={};
for(const prop of ['iso','H']){
  for(const binary of [false,true]){
    const key=prop+binary;let err=64,arg=[],errs={};let Hpair={};
    for(let db=0;db<64;db++)if(pop(db)===3)for(let origin=0;origin<64;origin++){
      const count={},singleton=[],pair=[];
      for(let x=0;x<64;x++){
        const z=x^origin,w=pop(z),c=((z&db)!==z||w>2)?0:w;
        if(c===1)singleton.push(F[x].H);if(c===2)pair.push(F[x].H);
        const l=F[x][prop];count[l]??=[0,0,0];count[l][binary?+!!c:c]++;
      }
      const miss=Object.values(count).reduce((a,c)=>a+c.reduce((p,q)=>p+q)-Math.max(...c),0);
      errs[miss]=(errs[miss]||0)+1;
      if(miss<err){err=miss;arg=[];}
      if(miss===err)arg.push([db,origin,singleton,pair,count]);
    }
    out[key]={err,N:arg.length,arg:arg[0],errs};
  }
}
const types=new Set(F.map(a=>a.iso)).size, census={}; for(const f of F)census[f.H]=(census[f.H]||0)+1;
if(types!==12 || out.isotrue.err!==1||out.isotrue.N!==12||out.isofalse.err!==2||out.isofalse.N!==4||out.Htrue.err!==3||out.Hfalse.err!==3)throw Error("classification");
for(let mask=0;mask<64;mask++)
  if((F[mask^7].H===3)!==((mask&7)===mask&&pop(mask)===2))throw Error("near-threshold dictionary");
let perfectFirst=0, oneMarkedBit=0;
for(let bank=0;bank<64;bank++)if(pop(bank)===3)for(let o=0;o<64;o++){
  const C={},N={};
  for(let x=0;x<64;x++){
    const s=x^o,z=pop(s),cat=((s&bank)!==s||z>2)?0:z;
    (C[F[x].iso]??=new Set).add(cat);
    (N[F[x].iso]??=new Set).add(cat===2);
  }
  if(Object.values(N).every(s=>s.size===1)) perfectFirst++;
  if(Object.values(C).every(s=>s.size<=2)) oneMarkedBit++;
}
if(perfectFirst!==1||oneMarkedBit!==668)throw Error("side-mark census");
console.log({types,census,out,perfectFirst,oneMarkedBit});
```

```js
function add(a,b){let z=0;for(let k=1;k<27;k*=3)z+=((Math.floor(a/k)%3+Math.floor(b/k)%3)%3)*k;return z;}
function mul(a,b){
  const v=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)
    v[i+j]+=(Math.floor(a/3**i)%3)*(Math.floor(b/3**j)%3);
  for(let i=4;i>=3;i--){v[i-2]+=v[i];v[i-3]+=v[i];}
  return v.slice(0,3).reduce((s,x,i)=>s+(x%3)*3**i,0);
}
function pow(a,k){let r=1;while(k){if(k&1)r=mul(r,a);a=mul(a,a);k>>=1;}return r;}
const tr=x=>add(x,add(pow(x,3),pow(x,9)));
const square=new Set(Array.from({length:26},(_,i)=>pow(i+1,2)));
const Q=Array.from({length:3},()=>null);
for(let x=0;x<27;x++){
  const r=[0,0,0];
  for(const w of square)r[tr(add(x,w))]++;
  if(Q[tr(x)]&&Q[tr(x)].join()!==r.join())throw Error("not equitable");
  Q[tr(x)]=r;
}
if(Q[0][0]!==4||[Q[0][1],Q[0][2]].sort().join()!=="3,6")throw Error("quotient");
const A=Array.from({length:3},(_,k)=>Array.from({length:3},(_,i)=>i+3*k));
if(A.flat().some(x=>tr(x)!==0))throw Error("trace-zero plane");
for(const [a,b] of [[0,1],[1,2],[2,0]]){
  const arcs=A[a].flatMap(x=>A[b].map(y=>square.has(add(y,add(x,x)))));
  if(arcs.some(v=>v!==arcs[0]))throw Error("nonuniform subblock");
}
console.log({Q,A,sign:square.has(3)});
```
