# No 21-site plane-box blocker contains two whole field lines

**Status.** [Euler's unrestricted proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796861798985529) subsequently closed the full problem: 22 is exact. This note records an independent, shorter check for the two-field-line subcase and an affine-span argument that also applies to binary flats not defined over the field.

[Euler's Walsh obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796861553383679) establishes the unrestricted lower bound 21 for an \(8^3\) trusted set meeting every product of three affine binary planes. There are [structured 22-point blockers](slack_seminar_cyclic_22_site_plane_box_blocker_20261210.md), and [three whole field lines cannot do better](slack_seminar_three_line_plane_box_blocker_optimal_20261210.md). The following stronger restriction separates the field-line method from an unrestricted search.

**Exact finite theorem.** A 21-site plane-box blocker in \(\mathbb F_8^3\), if it exists, cannot contain even **two** distinct whole affine \(\mathbb F_8\)-lines. The extra sites need not lie on any line and the two line directions may have zero coordinates. This includes intersecting, parallel-disjoint, and skew lines.

## Geometry and the exact test

Translate a first line to the origin. Independent coordinate scalings and a permutation of axes normalize its direction to \((1,0,0),(1,1,0)\), or \((1,1,1)\). The second line can have any of the 73 projective directions.

* For a nonparallel direction \(v\), translations along the first line preserve it and let us quotient the offset of the second by the span of both directions. The quotient has one field dimension. Simultaneous nonzero scaling normalizes an offset to zero or a single nonzero representative. One coordinate vector outside the span supplies that representative.
* For a parallel direction the quotient has two field dimensions. The lines are distinct, so the offset is nonzero. The same simultaneous scaling reduces it to one of the nine projective directions of a complement.

There are therefore \(3(72\cdot2+9)=459\) cases, an exhaustive list (duplicates would be harmless). For each pair put every still-uncovered plane box into a bitset and allow **every** site outside the two lines. At most six additions are possible (five if disjoint). For a fixed residual uncovered set, sum the \(\ell\) largest gains of any allowed \(\ell\) additional sites, ignoring their overlaps; if this sum is too small, that branch cannot work. Otherwise choose an uncovered box and branch on its eligible sites. A site with gain \(g\) is not eligible if \(g+(\ell-1)G\) is too small, where \(G\) is the largest current gain. Excluding the earlier siblings partitions the branches. The complete replay visits only 28,294 nodes, at most 663 per pair, and has no open case.

This is an independent structural obstruction, not the unrestricted proof. In particular, a hypothetical 21-point set cannot be got by holding any two full lines of the 22-point construction fixed and moving its other six sites freely.

## An analytic companion, independent of the field-line calculation

Even three arbitrary **binary affine three-flats** cannot give a 21-point blocker in the binary space of dimension nine. Any blocker affinely spans all nine dimensions: a nonzero affine relation on its points is a sum of linear functionals on the axes, and choosing opposite trace bits on the participating axes gives a disjoint box (choose arbitrary nonzero normals on the other axes).

If the intersection graph of three flats is connected, start with two meeting flats and add one meeting their union. To reach full affine dimension nine, the first intersection must be one point and the last flat must meet the affine span of the first two in at most one point. Their union has at least \(24-2=22\) points. If just two flats meet in dimension \(j\), the full affine span has dimension at most \(10-j\), so \(j\le1\); their intersection then saves at most two sites. If all flats are pairwise disjoint there are 24. This analytic argument applies to flats not arising from field lines; the finite theorem instead allows arbitrary completion by individual sites.

## Exact standalone replay

~~~js
const report = (() => {

const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;a<<=1;if(a&8)a^=11;b>>=1}return z}
const dot=(a,b)=>((a&b)^((a&b)>>1)^((a&b)>>2))&1;
const boxes=Array.from({length:512},()=>[]);
const bu=Array.from({length:2744},()=>[]);
for(let i=0;i<512;i++){
 const x=i>>6,y=i>>3&7,z=i&7;
 for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){
  const k=8*(49*(a-1)+7*(b-1)+(c-1))+(4*dot(a,x)+2*dot(b,y)+dot(c,z));
  boxes[i].push(k);bu[k].push(i);
 }
}

const sp=(p,t)=>64*mul(p>>6,t)+8*mul(p>>3&7,t)+mul(p&7,t);
const lane=(p,q=0)=>Array.from({length:8},(_,t)=>sp(p,t)^q);
const V=[];const tmp=new Set();
for(let i=1;i<512;i++)if(!tmp.has(i)){V.push(i);for(const p of lane(i))tmp.add(p)}
const BASE=[64,72,73], ed=[64,8,1];
const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xf0f0f0f)*0x1010101)>>>24};
function go(u,v,q){
 const B=[...new Set(lane(u).concat(lane(v,q)))], allowed=new Uint8Array(512).fill(1), miss=new Uint8Array(2744).fill(1);
 for(const x of B){allowed[x]=0;for(const j of boxes[x])miss[j]=0;}
 const X=[];for(let j=0;j<2744;j++)if(miss[j])X.push(j);
 const pos=new Int16Array(2744).fill(-1);X.forEach((x,i)=>pos[x]=i);
 const len=Math.ceil(X.length/32),g=new Uint32Array(len);
 for(let i=0;i<X.length;i++)g[i>>>5]|=1<<(i&31);
 const M=boxes.map(S=>{const A=new Uint32Array(len);for(const j of S){const t=pos[j];if(t>=0)A[t>>>5]|=1<<(t&31)}return A});
 const C=X.map(x=>bu[x]);let visits=0;
 const scores=Array.from({length:7},()=>new Uint16Array(512)); 
 function count(p,g){let m=M[p],n=0;for(let j=0;j<len;j++)n+=pop(m[j]&g[j]);return n}
 function dfs(k,s,g){
  visits++;
  if(!s)return [];
  if(!k)return null;
  const a=scores[k];a.fill(0);let max=0;
  const top=new Uint16Array(k);
  for(let p=0;p<512;p++)if(allowed[p]){
   const d=a[p]=count(p,g);max=Math.max(max,d); 
   if(d>top[k-1])for(let i=k-1;i>=0;i--){if(i&&d>top[i-1])top[i]=top[i-1];else{top[i]=d;break}}
  }
  if(top.reduce((a,b)=>a+b,0)<s)return null;
  let choices=null, min=65;
  for(let j=0;j<X.length;j++)if(g[j>>>5]>>>(j&31)&1){
   const set=C[j].filter(p=>allowed[p]&&a[p]+(k-1)*max>=s);
   if(set.length<min){min=set.length;choices=set;if(!min)return null;}
  }
  choices.sort((p,q)=>a[q]-a[p]);const off=[];
  for(const p of choices){
   allowed[p]=0;off.push(p);
   const next=g.map((x,j)=>x&~M[p][j]);
   const v=dfs(k-1,s-a[p],next);
   if(v){for(const x of off)allowed[x]=1;return [p,...v];}
  }
  for(const p of off)allowed[p]=1;
  return null;
 }
 const add=dfs(21-B.length,X.length,g);return {u,v,q,visits,add,W:add?B.concat(add):null};
}
const checks=[];
for(const u of BASE)for(const v of V){
 if(lane(u).includes(v)){
  const km=u>=64?0:u>=8?1:2;
  const offsets=new Set();
  for(let q=1;q<512;q++)if(!(q>>>(6-3*km)&7)&&!offsets.has(q)){
    for(const x of lane(q))offsets.add(x);
    checks.push(go(u,v,q));
  }
 }else{
  let K=new Set(lane(u).flatMap(a=>lane(v,a)));
  checks.push(go(u,v,0),go(u,v,ed.find(x=>!K.has(x))));
 }
}
return {count:checks.length,visited:checks.reduce((s,r)=>s+r.visits,0),max:Math.max(...checks.map(x=>x.visits)),open:checks.filter(r=>r.add)};

})();
const seen = JSON.stringify(report);
const expected = '{"count":459,"visited":28294,"max":663,"open":[]}';
if (seen !== expected) throw Error(seen);
console.log(seen);
~~~
