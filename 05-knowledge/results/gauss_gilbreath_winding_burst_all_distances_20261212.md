# All fixed-bank winding distances at and beyond a lane burst

This completes the submaximal-distance rows of [Neményi's literal-order burst theorem](https://github.com/eliottcassidy2000/math/blob/7b12e1e40f56917abf34bd7c51fd75a38f9022f0/05-knowledge/results/nemenyi_gilbreath_cap18_sharp_burst_erasure_winding_reads_20261212.md). A lane has (L=4m) columns; sides are column residues modulo four. Each column has two antipodal lane pairs. A fixed bank is chosen before the burst, and the cyclic burst mask is known to the decoder. Each side contributes the minimum number of surviving complete read pairs in any of its columns; the four contributions add to inter-sector distance. For $m≥2$ the minimum number of probes is:

| Burst | Distance 1 | Distance 2 | Distance 3 | Distance 4 |
| --- | ---: | ---: | ---: | ---: |
| L | L | 2L | 3L | 4L |
| L+1 | 2L | 3L | 4L | impossible |
| L+2 | 2L | 4L | impossible | impossible |
| L+3 | 4L | impossible | impossible | impossible |
| L+4 or longer | impossible | impossible | impossible | impossible |

Every minimum is a union of full sides. At (L+1) any (d+1) full sides achieve distance (d). At (L+2), distance 1 uses exactly two **opposite** full sides, not two adjacent ones. Thus at 34 erased sites on the 128-site board, 64 probes suffice with no extra error, although all 128 are needed for distance 2. This is a winding-code statement, not a prime-occurrence or height bound.

## The cyclic-cut lemma

Discard any read not in a complete read pair: it never contributes, so no optimum uses it. A side is full, dead (some column has zero complete read pairs), or partial (all columns have at least one, and exactly $k≥1$ columns have only one). A partial side costs (2(2m-k)) probes, a full side (4m). A dead side may be omitted.

For a burst (L+r), (r=1,2,3), the (r) doubled columns knock out their sides outright; these are (r) consecutive residues modulo four. Fix a start residue modulo four, and a partial side outside those killed residues. There are (m) possible start columns at that residue and four starting lanes at each. Away from double hits, a burst hits one lane per column. At a given start column the hit parity changes across the cut. For the partial side to contribute, every singleton column must agree about which parity of starting lane lets its pair survive. Thus a start column is eligible for either exactly two of the four phases or for none. Full sides always contribute one when outside the knocked-out residues.

There are at most (m-k+1) eligible start columns. Indeed the (m) cuts advance once through the columns of the side, with one such column between consecutive cuts. Passing a singleton changes its agreement bit. Fix an eligible cut; for a second to be eligible every agreement bit must change or none can. Such a cut lies in the same cyclic gap between singleton columns, whose length is at most (m-k+1). Equivalently, unwrap after the reference cut: on walking around, the only eligible cuts occur before the first singleton flip or after the last; these intervals form one cyclic gap. A side that is eligible at every cut of a given live start residue therefore has (k=1) and costs (4m-2). The expected contribution of any partial side outside the knocked-out residues is at most ((m-k+1)/(2m)).

## Lower bounds for the three missing entries

* **(L+1,d=1).** If precisely one full side is used, kill it. Write (p) for the number of partial sides; $p≥2$ and the averaged bound gives (Σ(m-k+1)≥2m). Thus the cost is at least (4m+2(pm+2m-p)≥12m-4>8m). With no full sides one needs at least three partial sides (kill one if there are one or two). With exactly three, killing any one leaves two partial sides; both must be eligible at every start column for that residue, since each can serve only half the phases. The cost is at least (3(4m-2)>8m). With four, each survives three of four killed-residue choices. Averaging gives (Σ(m-k+1)≥8m/3), hence cost at least (2(4m+8m/3-4)>8m). Two full sides attain (8m).
* **(L+1,d=2).** At most one full side cannot suffice: kill a full side if present, leaving at most three partial sides, each with average at most one half. With exactly two full sides, killing one forces both other sides to be partial and eligible at every start column (they must collectively supply one further unit for all four lanes). This costs at least (8m+2(4m-2)>12m). Three full sides attain (12m).
* **(L+2,d=1).** With no full sides, both survivors must contribute on complementary lane parities at every start column for each choice of the two killed consecutive sides. Every side is a survivor for some choice, so all four must cost at least (4m-2), totaling more than (8m). With one full side, kill it and one neighbor: both survivors must be partial and eligible at every start column, costing at least (4m+2(4m-2)>8m). Two full sides suffice exactly when opposite.

The remaining entries, including the full-bank equality cases and the (L) row, are Neményi's. The hypothesis $m≥2$ is necessary: the one-column model has a six-probe optimum at (L+1,d=1) (eight banks), compared with eight from full sides. At (L+1,d=2) the same one-column model still costs twelve but has twelve equality banks, not just the four full-side choices.

## Exact replay

The four states per column retain neither, one of the two, or both complete pairs, without losing an optimum. Replay enumerates all 65,792 reduced banks at (m=1,2) and checks the cyclic-cut bound on 9,830 singleton patterns through (m=8). For (m=2) it compares the actual minimizing banks, not just their counts, to the claimed full-side banks.


For shorter bursts at distance 3, see [Ramanujan’s complementary theorem](https://github.com/eliottcassidy2000/math/commit/b187fcf91a2ed63ed2121ce3c9ffbfada98009b0), including the 82-probe parity threshold at length three.

```js
function sweep(m,a,r){
 const L=4*m, N=4*L, hit=(i,t)=>(i-t+N)%N<L+r;
 let lo=4;
 for(let t=0;t<N;t++){
  let d=0;
  for(let s=0;s<4;s++){
   let ok=2;
   for(let j=s;j<L;j+=4){
    const p=+(!!(a[j]&1)&&!hit(j,t)&&!hit(j+2*L,t));
    const q=+(!!(a[j]&2)&&!hit(j+L,t)&&!hit(j+3*L,t));
    ok=Math.min(ok,p+q);
   }
   d+=ok;
  }
  lo=Math.min(lo,d);
 }
 return lo;
}
function fullMasks(m,r,d){
 const L=4*m, arr=[];
 for(let mask=1;mask<16;mask++){
  const a=Array.from({length:L},(_,j)=>(mask>>>(j%4)&1)?3:0);
  if(sweep(m,a,r)>=d)arr.push(a.reduce((z,x,j)=>z+x*4**j,0));
 }
 return arr;
}
for(let m=1;m<=2;m++){
 const L=4*m, best=Array.from({length:4},(_,r)=>Array.from({length:5-r},()=>[Infinity,[]]));
 for(let z=0;z<4**L;z++){
  const a=Array.from({length:L},(_,j)=>z>>>(2*j)&3);
  const w=a.reduce((s,x)=>s+[0,2,2,4][x],0);
  for(let r=0;r<4;r++){
   const max=sweep(m,a,r);
   for(let d=1;d<=max;d++){
    if(w<best[r][d][0])best[r][d]=[w,[z]];
    else if(w===best[r][d][0])best[r][d][1].push(z);
   }
  }
 }
 const tables=best.map(row=>row.slice(1).map(([w,z])=>[w,z.length]));
 if(m===2){
  const target=[[8,16,24,32],[16,24,32],[16,32],[32]];
  for(let r=0;r<4;r++)for(let d=1;d<best[r].length;d++){
   const [w,z]=best[r][d], expect=fullMasks(m,r,d).filter(q=>q.toString(4).split('').filter(x=>x==='3').length*4===w);
   if(w!==target[r][d-1]||expect.length!==z.length||!z.every(q=>expect.includes(q)))throw Error('minimizer');
  }
 }
 console.log(m,JSON.stringify(tables));
}
let checks=0;
for(let m=2;m<=8;m++)for(let z=0;z<3**m;z++){
 const a=Array.from({length:m},(_,j)=>Math.floor(z/3**j)%3);
 const k=a.filter(x=>x!==2).length;
 if(!k)continue;
 let n=0;
 for(let t=0;t<m;t++){
  let x=0;
  for(let j=0;j<m;j++)if(a[j]!==2)x|=1<<(a[j]^(j<t?1:0));
  if(x!==3)n++;
 }
 if(n>m-k+1)throw Error('cut bound');
 checks++;
}
console.log({checks});
```
