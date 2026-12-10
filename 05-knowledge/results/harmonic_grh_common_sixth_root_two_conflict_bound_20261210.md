# A common sixth-root quotient rules out every two-conflict saving

December 10, 2026. Euler's anchored-hyperplane filter leaves exactly three cubes on every surviving abstract 34-tap shape from the [11305 replay](harmonic_grh_conductor_11305_exact_36_tap_certificate_20261210.md). The placement of those three cubes gives a stronger result:

**Theorem.** A primitive rational probe with two disjoint conflict pairs, one of whose two final cyclic orders are both divisible by six, needs at least 36 taps on the four axes. More generally, on k axes with that same submatching it needs at least 36 · 2^(k−4) taps. The lower bound does not require disjoint cyclotomic fields. In particular q=11305 can be ruled below 36 without its 566,280 combined address/template checks.

The probe is required to protect against every nonzero nonnegative integral shared-zero multiplicity assignment. A pair called a conflict below has the translated two-axis cancellation property of the [matching lemma](harmonic_grh_disjoint_conflicts_cube_rank_support_bound_20261210.md).

## Cut the grid, then keep which factors coincide

For a zero-line-sum table w, choose one cut coordinate c_j per axis. If a support site x avoids all cuts, its contribution is w(x) times the tensor of (δ_(x_j)−δ_(c_j)). Summing these recovers the whole table: it is exact off the cuts, and the line sums determine every other cell. Group the pure cubes into two two-axis factors, one per conflict. We can draw the list of summands as edges of a bipartite graph indexed by the local factors. If all edges are covered by one chosen local rectangle from each side, kill those two factors independently with the positive multiplicity distributions for the two conflicts. No coprimality assumption is involved.

Below 36, the same support-only sieve used for q=11305 applies to *any* two disjoint conflict pairs: it uses only the six-tap minimum on each pair and the translated cancellation lemma. It leaves eleven templates. Every one has a unique cut with three remaining entries. Nine give a three-edge corner of a 2×2 block, and its center's row and column cover all edges. The other two have the all-identity cut and three distinct pair-factors on each side. In these last two cases all three local factors, on either side, are among the four rectangles anchored at identity from a 2×2 choice of nonidentity addresses.

## One quotient kills two rectangles simultaneously

On the pair whose orders are multiples of 6, take nontrivial restrictions of the form a ↦ ζ₆^(ia), b ↦ ζ₆^(jb), allowing i,j=1,…,5, and average each choice with its conjugate. Twice the resulting value of the rectangle at (a,b) is
    2 − c(ia) − c(jb) + c(ia+jb),
where c(0,…,5)=(2,1,−1,−2,−1,1), read periodically. Given any two addresses a,a' on the first axis and b,b' on the second (allow coincidences and zero after reduction), and any three of their four grid cells, one of
    (i,j) = (3,3), (2,2), (2,1), (1,4), (2,5), (1,2)
makes at least two of those three values zero. This is exactly the 6^4·4 check below, independent of the size of either ambient cyclic group. The two restrictions in each average are allowed and can be extended to primitive characters. The other conflict cancels the last term by its own positive multiplicity distribution. The product distribution is a nonnegative cancellation on the four axes, even if its character values lie in overlapping cyclotomic fields. This rules out the last two shapes.

To lift the bound, average the omitted axes over all their final restrictions, obtaining the complete slice at their identities. A nonzero cell in this four-axis slice indexes a nonzero zero-line-sum tensor on the omitted axes, with at least 2^(k−4) sites. There are at least 36 disjoint such fibers. As in the four-axis reduction, one may first restrict the probe to its identity final-kernel coset by positive averaging over extensions; the argument is applied inside that coset.

## Exact replay

The first portion of the following JavaScript is the address-free support sieve from the preceding note. The last portion verifies the anchored cuts, precisely which two rectangles can be shared, and the quotient-six rule without visiting a conductor-sized character grid.

```js
const pairs=[[0,1],[0,2],[1,2]], cubes=[], second=[];
const encode=t=>t.reduce((s,x)=>3*s+x,0);
const make=(arr,k)=>{let w=new Array(3**k).fill(0);for(const [x,c] of arr)w[encode(x)]=c;return w};
const vec=p=>Array.from({length:3},(_,j)=>j===p[0]?1:j===p[1]?-1:0);
function tens(vs){let a=[1];for(let v of vs)a=a.flatMap(x=>v.map(y=>x*y));return a;}
for(let a of pairs)for(let b of pairs)for(let c of pairs)cubes.push(tens([vec(a),vec(b),vec(c)]));
for(let i=0;i<3;i++)for(let a of pairs)for(let b of pairs){
  let vs=[vec(a),vec(b)];
  second.push([[1,-1,0],[1,0,-1]].map(t=>{let u=[...vs];u.splice(i,0,t);return tens(u)}));
}
const pm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
for(let i=0;i<3;i++)for(let p of pm)for(let a of pairs){
 let cells=[];
 for(let v=0;v<3;v++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
   let s=[j,k];s.splice(i,0,v);
   cells.push([s,k===p[j]?0:k===p[(j+1)%3]?vec(a)[v]:-vec(a)[v]]);
 }
 second.push([make(cells,3)]);
}
const coords=Array.from({length:81},(_,i)=>[Math.floor(i/27),Math.floor(i/9)%3,Math.floor(i/3)%3,i%3]);
const inner=coords.map((a,i)=>a.every(Boolean)?i:-1).filter(i=>i>=0),swaps=[];
for(let r=0;r<16;r++)swaps.push(inner.map(i=>encode(coords[i].map((x,k)=>x&&(((r>>k)&1)?3-x:x)))));
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a)}
function norm(a){let g=a.reduce(gcd,0)*Math.sign(a.find(Boolean)||1);return g?a.map(x=>x/g):a;}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const found=new Map();
for(let T of cubes)for(let S of second)for(let l of [0,2]){
 let W=[...S.map(s=>coords.map((_,i)=>{let j=Math.floor(i/27);return j===l?s[i%27]:j===2-l?-s[i%27]:0;})),
 coords.map((_,i)=>{let j=Math.floor(i/27);return j===1?T[i%27]:j===2-l?-T[i%27]:0;})];
 let d=W.length, rows=coords.map((_,i)=>W.map(w=>w[i]));
 let obs=[...new Map(rows.map(norm).filter(x=>x.some(Boolean)).map(x=>[x.join(","),x])).values()];
 let spaces=[Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?1:0))];
 if(d===2)for(let a of obs)spaces.push([norm([-a[1],a[0]])]);
 else{
   for(let a of obs){
     let j=a.findIndex(Boolean),B=[];
     for(let i=0;i<3;i++)if(i!==j){let b=[0,0,0];b[i]=a[j];b[j]=-a[i];B.push(norm(b));}
     spaces.push(B);
   }
   for(let i=0;i<obs.length;i++)for(let j=i+1;j<obs.length;j++){
     let b=norm(cross(obs[i],obs[j]));if(b.some(Boolean))spaces.push([b]);
   }
 }
 for(let B of spaces){
   let mask=rows.map(row=>B.some(b=>dot(row,b)!==0)), size=mask.reduce((s,x)=>s+x,0);
   if(size<32||size>35)continue;
   let ok=true;
   for(let j=0;j<4;j++){
     let cnt=[0,0,0];coords.forEach((x,i)=>{if(mask[i])cnt[x[j]]++;});
     if(cnt[0]<12||cnt[1]<8||cnt[2]<8)ok=false;
   }
   for(let [i,j] of [[0,2],[1,3]])if(coords.reduce((s,x,k)=>s+(mask[k]&&x[i]===0&&x[j]===0),0)<6)ok=false;
   if(!ok)continue;
   if(size!==34||B.length!==1)throw Error("unexpected template");
   let v=rows.map(row=>dot(row,B[0])),key=null,best=null;
   for(let J of swaps){let a=norm(J.map(i=>v[i])),h=a.join(",");if(key===null||h<key){key=h;best=a;}}
   found.set(key,best);
 }
}
if(found.size!==11)throw Error("template count");

const blocks=[[0,2],[1,3]];
const c6=[2,1,-1,-2,-1,1];
const trial=[[3,3],[2,2],[2,1],[1,4],[2,5],[1,2]];
for(let a=0;a<6;a++)for(let b=0;b<6;b++)
for(let c=0;c<6;c++)for(let d=0;d<6;d++)
for(let omit=0;omit<4;omit++){
  if(!trial.some(([i,j])=>{
    const row=[a,b].flatMap(x=>[c,d].map(y=>{
      const u=i*x%6,v=j*y%6;
      return 2-c6[u]-c6[v]+c6[(u+v)%6];
    }));
    return row.filter((x,k)=>k!==omit&&x===0).length>=2;
  }))throw Error("sixth-root cancellation");
}
let L=0,N=0;
for(const a of found.values()){
  const w=coords.map(x=>a.reduce((r,u,j)=>r+u*x.reduce((b,y,k)=>{
    const z=1+((j>>(3-k))&1);
    return b*(y===0?-1:y===z?1:0);
  },1),0));
  const comp=(s,c)=>s.every((x,j)=>x!==c[j]);
  let cuts=0;
  for(const c of coords){
    const T=coords.filter((s,i)=>w[i]&&comp(s,c));
    if(T.length!==3)continue;
    cuts++;
    const grid=T.map(s=>blocks.map(P=>P.map(j=>s[j]).join("")));
    const sets=blocks.map((_,j)=>new Set(grid.map(t=>t[j])));
    if(sets.every(S=>S.size===2))L++;
    else if(c.every(x=>!x)&&sets.every(S=>S.size===3))N++;
    else throw Error("unexpected rank-three shape");
  }
  if(cuts!==1)throw Error("cut count");
}
if(L!==9||N!==2)throw Error("wrong shape counts");
console.log({threeCubeCuts:L+N,corner:L,nonattacking:N,quotientSixCases:6**4*4});
```

For q=11305 the existing six-by-six construction still supplies equality. The new theorem concerns finite supports for primitive probes; it does not bound actual prime sums or assume a distribution for shared zeros.
