# A two-axis tensor seam can support four circuit arms, but never five

Extend the [two-chart calculation](https://github.com/eliottcassidy2000/math/commit/6e2ec7656cdfae8f18fd18866312e546114a1e03). Give every arm the same two shared axes and its own separate private axis. Put a chordless hexagon or heptagon on each three-axis chart, and take the symmetric difference of the arms. Points on the common 3-by-3 plane can cancel in any pattern, not just at one mark.

**For the resulting flags to be a circuit, there can be at most four arms.** The bound is sharp even when every arm contains the mark 000 in its own chart. In the depth-123 rank-five block there is room for three such arms; at a fixed mark and three labeled private axes there are exactly 2,592 chordless circuits from this construction. In rank six there are 4,608 from four labeled arms. The following counts allow any cancellation pattern on the shared plane, so they are not subject to the earlier requirement that pairwise intersections equal the mark.

| Labeled arms | Heptagon arms | Boundary size | Chordless circuits at the fixed marked chart family |
|---:|---:|---:|---:|
| 3 | 1 | 13 | 288 |
| 3 | 2 | 14 | 1,152 |
| 3 | 3 | 15 | 1,152 |
| 4 | 3 | 19 | 1,536 |
| 4 | 4 | 20 | 3,072 |

Each boundary in the table contains exactly one surviving shared-plane flag. Row counts are distinct boundaries within that fixed chart family; they are not counts modulo permutations of the whole tensor grid.

## A four-bit seam dictionary

On an arm, project its private factor to the quotient by the marked vector. Every off-plane flag survives as one of the nine pure two-factor flags; every plane flag disappears, and every other arm is killed. The projected off-plane flags of one arm are distinct (a duplicate would have been a chord) and sum to zero. There are four or five of them: a hexagon slices (2,2,2), a heptagon (2,2,3). A zero sum of four or five distinct nonzero flags is a circuit, since neither it nor a proper zero subset can have a complement of size one or two.

Consequently any zero-sum subset of the glued boundary contains the whole off-plane part of a selected arm or none of it. Replace each such part by its **seam signature**, the XOR of that arm's plane flags. The remaining variables are the individual uncanceled plane flags. Circuit minimality is exactly nullity one in this four-bit dictionary.

For either arm, the plane contains two or three flags, pairwise in distinct rows and distinct columns. A sum of two is an invertible binary 2-by-2 matrix: send the two row and column vectors to the two basis vectors. For three, permute the symbols to put them on the diagonal; in the basis their sum is the invertible antidiagonal matrix. So every arm signature is one of the six invertible matrices. In the bit convention of the replay they split into the two three-point zero-sum lines {6,11,13} and {7,9,14}. For five or more arms, a repeated signature yields a smaller two-arm zero sum, or three signatures on one line yield a smaller three-arm zero sum. Either contradicts minimality. This bound does not require a common marked flag to be present in the arms.

The count of marked constructions only needs plane footprints: the surviving seam sites are the XOR of footprints. Any cross-arm chord is either a chord between two surviving seam flags, or a surviving seam flag equal to the projection of an off-plane flag of an arm. Two flags off the plane on distinct arms already differ in at least two private coordinates. Test those chord conditions, then the four-bit rank condition. This analyzes boundaries, not their minimum fills or comparison outcomes.

## Exact replay

The script builds the 8 marked hexagons and 28 marked heptagons, calculates each arm's footprint, forbidden seam sites and four-bit signature, and checks all assignments to labeled charts. For three or more arms repeated signatures can be discarded before rank testing.

```js
console.log(JSON.stringify((()=>{

function build(n){
 let B=[{v:1,w:[]}];
 for(let j=0;j<n;j++){const k=1<<j;B=B.flatMap(({v,w})=>[v,v<<k,v^(v<<k)].map((y,i)=>({v:y,w:w.concat(i)})));}
 return B;
}
const ham=(u,v)=>u.reduce((s,a,i)=>s+(a!==v[i]),0);
const core=build(3), blocks={6:[],7:[]};
for(const n of [6,7]){
 const a=[0];
 function rec(i,v){
  if(a.length===n){if(!v)blocks[n].push(a.slice(1));return;}
  for(let j=i;j<=core.length-(n-a.length);j++)if(a.every(x=>ham(core[x].w,core[j].w)>=2)){
    a.push(j);rec(j+1,v^core[j].v);a.pop();
  }
 }
 rec(1,core[0].v);
}

const W=build(2), lookup=new Map(W.map(({w},i)=>[w.join(),i]));
const arms=[];
for(const size of [6,7])for(const a of blocks[size]){
 const seam=[0,...a.filter(i=>core[i].w[2]===0)].map(i=>lookup.get(core[i].w.slice(0,2).join()));
 const tail=a.filter(i=>core[i].w[2]!==0).map(i=>lookup.get(core[i].w.slice(0,2).join()));
 const sig=seam.reduce((x,i)=>x^W[i].v,0), sm=seam.reduce((x,i)=>x|(1<<i),0), tm=tail.reduce((x,i)=>x|(1<<i),0);
 arms.push({size,sm,tm,sig,tail,a:a.map(i=>core[i].w.join(""))});
}
function rank(v){
 const p=[0,0,0,0];let r=0;for(let a of v)for(let i=3;i>=0;i--)if(a&(1<<i)){if(!p[i]){p[i]=a;r++;break;}a^=p[i];}return r;
}
const H=Array.from({length:512},(_,m)=>W.flatMap((e,i)=>m&(1<<i)?[i]:[]));
const good=H.map(x=>x.every((a,i)=>x.slice(i+1).every(b=>ham(W[a].w,W[b].w)>=2)));
const out={};
for(const t of [2,3,4]){
 const S={valid:0,chordless:0,by:{},unique:{},mult:{},ex:{},countAll:0}; const keyCount=new Map();
 function rec(i,seam,forbid,vec,tailCount,hept,v){
  if(i===t){
   S.countAll++;
   if((seam&forbid)||!good[seam])return;S.chordless++;
   const b=H[seam], generators=vec.concat(b.map(i=>W[i].v));
   if(rank(generators)!==generators.length-1)return;
   S.valid++;
   const k=[hept,tailCount+b.length,b.length];
   S.by[k]=(S.by[k]||0)+1;
   const key=[k,seam,...v.map(a=>a.a.filter(x=>x[2]!=="0").join(","))].join("/");const old=keyCount.get(key)||0;keyCount.set(key,old+1);
   if(!old)S.unique[k]=(S.unique[k]||0)+1;
   if(!S.ex[k])S.ex[k]={v:v.map(a=>[a.size,a.a]),b:b.map(i=>W[i].w.join("")),vec};
   return;
  }
  for(const a of arms){
   if(t>=3&&vec.includes(a.sig))continue;
   rec(i+1,seam^a.sm,forbid|a.tm,vec.concat(a.sig),tailCount+a.tail.length,hept+(a.size===7),v.concat(a));
  }
 }
 rec(0,0,0,[],0,0,[]);for(const x of keyCount.values())S.mult[x]=(S.mult[x]||0)+1;out[t]=S;
}
return {sigs:[...new Set(arms.map(a=>a.sig))].sort((a,b)=>a-b),out};

})(),null,2));
```
