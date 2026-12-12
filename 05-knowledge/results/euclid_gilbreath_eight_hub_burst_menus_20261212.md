# Sharp minimum-bank menus for the eight-hub ring

Use the binary winding sector of [Cauchy's row-88 phase](https://github.com/eliottcassidy2000/math/commit/497240a220e99c4ff3cdc318bec030e52283f3e5). These are linear readout bounds, not claims about prime occurrence.

Write B for the number of ring bundles, m for the columns per bundle, L=Bm for the literal lane length. Columns j of the same residue modulo B belong to one bundle. The two endpoint pairs in column j are the antipodal pairs starting at j and j+L in physical site order (period 4L). After erasures a bundle contributes the minimum number of complete pairs over its columns. Sum these contributions to get distance between the two winding sectors.

A fixed menu is prepared before the burst; after the location is known, choose one bank. For a contiguous burst of length L+r with 0<=r<B and target 1<=d<=B-r:

    smallest bank after seeing the burst: 2md sites;
    smallest menu at that per-bank size: ceil(2L/(B+1-r-d)).

The formula is for the ring, not for the earlier six-hub graph with a two-route minimum. It specializes to the earlier four-hub minimum-menu formula.

## Interval certificate

Ignore incomplete pairs, which never help. Every column loses at least one site, so a surviving bundle contributes at most 1; it needs a complete pair in every column. At cost exactly 2md, a useful bank has exactly d bundles with one chosen pair per column.

Work modulo 2L in the start coordinate: since each pair is antipodal, the entire success condition is invariant under shifting a burst by 2L. A chosen pair is now one point on this circle. A bundle's m chosen points have one common residue modulo B, and project to the m distinct columns in that bundle modulo L. It is possible to miss all chosen points in a burst of length L+r iff there is a cyclic gap of at least L+r+1 between successive chosen points. There can be only one such gap. The remaining point span is at least B(m-1)=L-B, because all points have the same residue modulo B. Any span strictly above L-B is at least L, and then no positive survival interval is possible. Therefore any viable selection consists of m consecutive points in the B-spaced cyclic order. It survives exactly B-r consecutive reduced burst starts. The start residue modulo B is determined by the bundle (with a common offset), and all intervals with that residue occur by rotating the selected run in B steps.

In a minimum-size bank the d surviving intervals have different starting residues and each length B-r. If their intersection is nonempty, unwrap at a common point; its length is at most B+1-r-d. Conversely d intervals with consecutive start positions give any desired interval of that maximum length, and their residues pick distinct bundles. Cover the 2L starts with such intervals to attain the ceiling. This is an exact packing lower bound and a literal construction.

For B=8, m=4, every distance-three adaptive bank has 24 probes. At bursts 32 through 37, the minimum menu sizes at 24 probes are 11,13,16,22,32,64, respectively. At 38, even full read cannot guarantee distance three.

## A fixed-bank control: the first jump is 48 to 64

For the literal board, one fixed bank guaranteeing distance d after a length-33 burst uses exactly 16(d+1) sites for every 1<=d<=7. Choose d+1 full bundles for the upper bound: only one is killed by the extra site. For the lower bound count complete pre-erasure pairs rather than sites. A live bundle costs at least m pairs; a fully read bundle costs 2m.

Suppose the cost is below 2m(d+1) pairs. If there is any full bundle, choose antipodal-lane-separated starts t and t+L that double-hit the same column in it. The full bundle is dead in both. Every other full bundle contributes at most two across the two starts, and each partial bundle at most one, because a weak chosen pair cannot survive both these starts. The pre-erasure baseline summed across both starts was at most floor(cost/m)<=2d+1, so killing the full bundle forces the sum below 2d.

If there is no full bundle, a partial bundle with z double-read columns, 0<=z<m, has m-z weak columns. Its allowed reduced-start interval before double-hit exclusion has length at most B(z+1)-r by the same point-span argument (or it is empty). Double-hit exclusion leaves at most (z+1)(B-r) starts: at most B-r in each B-cycle and in the remaining run of length B-r. Its average contribution is at most (z+1)(B-r)/(2Bm), and its pair cost is m+z. Since (z+1)/(m+z)<=m/(2m-1), for B=8,m=4,r=1 the total mean under the assumed budget is strictly below (d+1)/2<=d. So no such bank exists. The same proof works for r=1 whenever B<=2m. At burst 32, the mean is at most half the pre-erasure baseline and d full bundles attain 4md, hence 48 for distance three. The long-burst fixed budgets between these cases and the known full-bank extreme are not asserted here.

## Replay

```js
function check(B,m,r){
 const L=B*m,N=4*L,H=2*L, g=B-r;
 const hit=(i,t)=>(i-t+N)%N<L+r;
 const range=t=>Array.from({length:g},(_,j)=>(t+j)%H);
 const possible=new Map();
 for(let a=0;a<B;a++){
   let partial=new Map();
   for(let mask=0;mask<2**m;mask++){
     let starts=[];
     for(let t=0;t<H;t++){
       if(Array.from({length:m},(_,j)=>a+B*j+L*((mask>>j)&1)).every(i=>!hit(i,t)&&!hit(i+H,t)))starts.push(t);
     }
     if(!starts.length)continue;
     if(starts.length!==g) throw Error([B,m,r,a,mask,starts]);
     const set=new Set(starts), s=starts.find(t=>!set.has((t+H-1)%H));
     if(s===undefined||range(s).some(t=>!set.has(t)))throw Error("not interval");
     possible.set(s,[a,mask]);partial.set(s,mask);
   }
   if(partial.size!==2*m)throw Error([B,m,r,a,partial.size]);
 }
 if(possible.size!==H)throw Error("missed start");
 for(let d=1;d<=g;d++){
   const width=g+1-d, covered=new Set();
   for(let t=0;t<H;t+=width){
     const starts=Array.from({length:d},(_,j)=>(t-j+H)%H), chosen=starts.map(s=>possible.get(s)[0]);
     if(new Set(chosen).size!==d)throw Error("repeat bundle");
     const common=Array.from({length:H},(_,j)=>j).filter(j=>starts.every(s=>(j-s+H)%H<g));
     if(common.length!==width)throw Error("wrong width");
     for(const j of common)covered.add(j);
   }
   if(covered.size!==H)throw Error([B,m,r,d,"gap"]);
 }
}
for(const B of [4,6,8])for(let m=1;m<=8;m++)for(let r=0;r<B;r++)check(B,m,r);
console.log("all interval banks and menus for B=4,6,8 and m<=8");
```
