# Degree-nine four-page pair: complete marked-port reinsertion atlas

Hardy's [cross-Sperner entropy bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797960407213219), [Shannon's nine-site atlas](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md) and the independently established [five-page pair reduction](https://github.com/eliottcassidy2000/math/blob/6a7dd8931736690c2192e3de753029bfc002a1c0/research/kaczynski-erdos151-degree-nine-five-page-paired-star-reduction.md) leave a fully finite next object. Here we test **all** degree-four marked links, including small and empty feasible banks, and all relative port identifications.

## Exact local universe

In a minimal degree-nine obstruction every triangle-free link is hostile (edge-bipartization number >=2) and maximum degree <=4. At the endpoint of a four-page edge mark the other hub u, its four independent common ports A, and four remaining sites B (pad with isolated sites if fewer than nine total). The B-graph is triangle-free and has >=2 edges, since otherwise A vs everyone else is a zero/one-defect cut. Every A-site attaches to an independent subset of B, of size <=3; every B-site has total link degree <=4. Enumerate B on four named vertices and sorted A-subset lists; canonicalize by B-permutations and sorting the A list. A minimum cut defect >=2 accepts exactly 1,608 such representatives before deduplication and **93 marked-link types** afterward. These are types of (link, hub), up to A- and B-permutation, not counts of unrooted link graphs.

Delete the hub u. For each frozen edge coloring of the remaining eight-site link, enumerate all 256 possible spoke-bit vectors. Project admissible vectors to the four ports, as a 16-bit set. Across 93 types there are 65,664 frozen signings, 10,546 distinct type-local profiles, and 3,161 globally distinct profiles after all 24 port permutations. Six marked-link types admit an empty profile; the other 87 always have some feasible spoke extension.

A profile pair P,Q fails exactly if every x in P and y in Q has a common one and a common zero. Otherwise select legal spoke lifts, and choose uv's bit to avoid monochromatic triangles through both hubs. This is necessary and sufficient for two-star reinsertion. Crucially the two frozen link edge sets are disjoint: common ports are independent and all remaining neighbors of u and v are distinct by definition.

## Result

Among the 93*94/2 unordered rooted-type pairs, test all 24 relative port permutations (including equivalent permutations deliberately). Of 104,904 type-pair/alignment trials, exactly **78,922 are universally reinsertable**. 3,692 of 4,371 type pairs have at least one safe alignment; 3,022 have all 24 safe alignments, and 670 depend on the alignment. The six empty-bank types have no universally compatible partner. Of all 3,161 profiles, 7,138 unordered profile pairs (including self-pairs) are incompatible, of which 3,977 involve two nonempty banks. All 2,243 nonempty profiles outside the 917 nonempty incompatible-profile endpoints work against every nonempty bank. This is the exact physical pair extension, not an entropy sufficient criterion.

Consequently a minimal degree-nine obstruction with pages <=4 must avoid every one of those 78,922 marked pairings at its four-page edges. Coarse degree profiles already eliminate 119 of 311 occurring multisets of the four pairs of actual incident page counts, where the two counts within each pair are themselves sorted. This is a necessary filter, not a global realization or a solution to #151.

## Reproducible JS

```js
const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
const perm=a=>a.length===0?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
const P=perm([0,1,2,3]),E4=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E4.push([i,j]);
const ix=(a,b)=>E4.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
function canon(B,A){let best=1<<22;
 for(let p of P){let d=0;for(let [i,j] of E4)if(B>>ix(p[i],p[j])&1)d|=1<<ix(i,j);
  let a=A.map(s=>p.reduce((r,v,i)=>r|((s>>v&1)<<i),0)).sort((a,b)=>a-b);
  let k=d|(a[0]<<6)|(a[1]<<10)|(a[2]<<14)|(a[3]<<18);best=Math.min(best,k);}
 return best;
}
let gr=new Map(),all=0;
for(let B=0;B<64;B++){
 let eb=E4.filter((_,i)=>B>>i&1),tri=false;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<4;k++)if((B>>ix(i,j)&1)&&(B>>ix(i,k)&1)&&(B>>ix(j,k)&1))tri=true;
 if(eb.length<2||tri)continue;
 let db=Array(4).fill(0);for(let [i,j] of eb)db[i]++,db[j]++;
 let S=Array.from({length:16},(_,i)=>i).filter(s=>pc(s)<=3&&eb.every(([i,j])=>!((s>>i&1)&&(s>>j&1))));
 for(let i=0;i<S.length;i++)for(let j=i;j<S.length;j++)for(let k=j;k<S.length;k++)for(let l=k;l<S.length;l++){
  let A=[S[i],S[j],S[k],S[l]];if(db.some((d,i)=>d+A.filter(s=>s>>i&1).length>4))continue;
  let min=20;for(let x=0;x<16;x++){
   let c=eb.filter(([i,j])=>((x>>i)&1)===((x>>j)&1)).length;
   for(let a of A){let z=pc(a&x);c+=Math.min(1+pc(a)-z,z);}
   min=Math.min(min,c);}
  if(min<2)continue;all++;let key=canon(B,A);if(!gr.has(key))gr.set(key,{B,A});
 }
}
const masks=Array.from({length:16},(_,x)=>P.map(p=>p.reduce((r,v,i)=>r|((x>>v&1)<<i),0)));
let rows=[],bank=new Set(),count=0,profileCount=0,empty=0;
for(let [id,{B,A}] of gr){
 let E=E4.filter((_,i)=>B>>i&1).map(([i,j])=>[i+4,j+4]);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(A[i]>>j&1)E.push([i,j+4]);
 let filters=E.map(([i,j])=>[0,1].map(c=>{let m=0n;
  for(let x=0;x<256;x++)if(((x>>i)&1)!==c||((x>>j)&1)!==c)m|=1n<<BigInt(x);return m;}));
 let Q=new Set();
 function go(j,m){if(j===E.length){count++;m|=m>>128n;m|=m>>64n;m|=m>>32n;m|=m>>16n;Q.add(Number(m&65535n));return;}
  go(j+1,m&filters[j][0]);go(j+1,m&filters[j][1]);}
 go(0,(1n<<256n)-1n);profileCount+=Q.size;if(Q.has(0))empty++;
 let U=Array.from({length:24},(_,p)=>[...Q].map(q=>{let r=0;for(let x=0;x<16;x++)if(q>>x&1)r|=1<<masks[x][p];bank.add(r);return r;}));
 rows.push({id,A,Q,U});
}
let vals=[...bank],badAdj=new Map(vals.map(x=>[x,new Set()])),badPairs=0,nonzeroBad=0;
let good=Array.from({length:16},(_,x)=>Array.from({length:16},(_,y)=>(x&y)===0||((~(x|y))&15)===0));
for(let i=0;i<vals.length;i++)for(let j=i;j<vals.length;j++){
 let a=vals[i],b=vals[j],ok=false;
 for(let x=0;x<16&&!ok;x++)if(a>>x&1)for(let y=0;y<16;y++)if((b>>y&1)&&good[x][y]){ok=true;break;}
 if(!ok){badPairs++;if(a&&b)nonzeroBad++;badAdj.get(a).add(b);badAdj.get(b).add(a);}
}
for(let row of rows)row.bad=new Set([...row.Q].flatMap(q=>[...badAdj.get(q)]));
let total=0,safe=0,safePairs=0,partial=0,groups={};
for(let i=0;i<rows.length;i++)for(let j=i;j<rows.length;j++){
 let a=rows[i],b=rows[j],c=0;
 for(let p=0;p<24;p++){let yes=!b.U[p].some(q=>a.bad.has(q));c+=yes;safe+=yes;total++;
  let da=a.A.map(x=>1+pc(x)),db=P[p].map(k=>1+pc(b.A[k]));
  let g=da.map((x,i)=>[x,db[i]].sort().join("")).sort().join(",");
  let r=groups[g]??=[0,0];r[+yes]++;
 }
 if(c)safePairs++;if(c&&c!==24)partial++;
}
console.log({all,types:gr.size,count,profileCount,profiles:bank.size,empty,badPairs,nonzeroBad,total,safe,safePairs,partial,groups:Object.keys(groups).length,always:Object.values(groups).filter(r=>r[0]===0).length});
```

## Niche archive routes

- [October square-sum / Monster port transfer](https://github.com/eliottcassidy2000/math/blob/e6af8a6222eef80f3f4f7cc72782f1885914a367/05-knowledge/results/session32_square_monster_20261023/ports/PORT_TRANSFER.md) contains an exact 255-local-state/10-global-solution pairing audit. Here the same local-to-global distinction governs 93 marked links and the 24 actual port identifications.
- [Gilbreath 389 seam, single carry and four prime histories](https://github.com/eliottcassidy2000/math/blob/e6af8a6222eef80f3f4f7cc72782f1885914a367/research/gilbreath-389-seam-single-carry-and-four-prime-histories.md) distinguishes equal scalar apices from different outgoing pairs: feasible-bank size cannot replace the actual 16-bit set.
- [Graceful ternary/Chan–Pak rectangle](https://github.com/eliottcassidy2000/math/blob/e6af8a6222eef80f3f4f7cc72782f1885914a367/05-knowledge/results/chanpak_graceful_ternary_20261115/RECTANGLE.md) suggests preserving the fixed boundary and enumerating independent choices inside the paired templates, rather than a single scalar count.

Next step: propagate incompatibility labels around the entire graph of four-page edges and remove the six empty-bank local types using a larger physical deletion. All types here are finite local tests; global degree-nine and Erdős 151 are still open.
