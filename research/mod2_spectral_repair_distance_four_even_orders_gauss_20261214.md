# Distance-four modular spectral repair at every even order

**Theorem (exact, finite-defect replay for the lower bound).** After a complete registered spectrum bank modulo 2, the sharp universal fixed individual-entry budget to correct a wrong entry plus a known erasure (or three known erasures) is
```
n = 3a       : 8a+2
n = 3a+1     : 8a+4
n = 3a+2     : 8a+8
```
for even n≥2. Repeats are needed only at n=2. This is the **even-cut**, not the balanced-cut, matrix repair model; compare [Weil's modular distance-three result](https://github.com/eliottcassidy2000/math/commit/a8ed3e3c3dc684c91d66f43764e4529d0b70ebb3) and [Ramanujan's integer-spectrum distance-four result](https://github.com/eliottcassidy2000/math/commit/2ea7614d28adcf47d450433f4c16afcda3934c80).

## Lower bound: all unbounded vertices compress to two parity marks

By the [mod-2 even-cut criterion](https://github.com/eliottcassidy2000/math/commit/5501951dd8b99bb3963cbab5b9ca5097a7d1a1cc), it suffices and is necessary to put four marked edges across every nonempty proper even vertex subset of the bipartite mark multigraph (n rows and n columns). At n=2 each of two complementary pairs of cells must receive four total reads, giving eight, attained by doubling every cell.

For n≥4 suppose a cheaper graph exists. Its edge count m is <3n. An isolated vertex forces all others to have degree at least four by testing pairs, impossible. At a leaf the same test forces all others to have degree at least three and its neighbor to have degree at least five, again costing ≥3n. Thus the minimum degree is two, and some degree is two since m<3n. Call degrees 2,3,≥4 low, medium, high. Testing pairs shows low vertices attach only to high vertices, and medium-medium edges never repeat. Both sides contain high vertices, since an opposite side without any low vertex costs ≥3n. No proper cut of any parity has width below two: a width-zero/one even cut is already forbidden; in an odd cut of width zero or one, toggle any degree-two vertex, giving a proper even cut of width at most three. Indeed an odd singleton shore with width at most one contradicts minimum degree two, so the toggle cannot result in an empty or full shore.

Let u,v be the numbers of medium rows, columns; let t be the number of medium-medium edges, c the number of high-high edges; let s_R,s_C be the total excess above degree four of high rows, columns. Counting all high incidences to nonlow vertices gives `3(u+v)−2t+2c`. Combining this with the degree sums gives the exact defect identity
```
E=6m−16n = 4(u+v)+2(s_R+s_C+c−t).
```
For example, writing M=u+v, h=number of highs and s=s_R+s_C, then `2m=4n+M+2h+s` and `4h+s=2(2n−M−h)+3M−2t+2c`. In particular `E≥M+2(s+c)≥0` since `2t≤3M`. Just the candidate defects `0,2,4,6,10` could beat the claimed budgets (computed within each congruence class n mod 3).

Compress high rows and low columns into bank A, and high columns and low rows into bank B. Every low edge is now internal to one bank. The remaining edges are c bank-to-bank probes, the simple medium bipartite graph, and from each medium vertex its missing degree up to three all to its opposite-side bank. In particular the incidences from A/B to medium vertices are `a_R=3v−t, a_C=3u−t`. From the degree balances within the two banks, the necessary conditions and the two bank parities are
```
a_R+c ≡ s_R (mod 2),     a_C+c ≡ s_C (mod 2),
|A| ≡ (u+v+s_R−s_C)/2 (mod 2),
|B| ≡ (u+v+s_C−s_R)/2 (mod 2).
```
For the parities, if h_R,h_C are the high counts then subtract the two balances
`4h_R+2h_C=2n+v−t+c−s_R` and
`2h_R+4h_C=2n+u−t+c−s_C`, and substitute into `|A|=n+h_R−h_C−v`. All medium vertices have parity one. Every cut in the compressed graph is an actual cut of that parity in the original.

The finite replay checks the necessary compressed condition: across any proper nonempty subset, width ≥2 and if its mass parity is zero, width ≥4. It enumerates `u+v≤E`, `2(s_R+s_C+c)≤E−(u+v)`, determines t from the defect equation, and enumerates the simple bipartite medium adjacency with prescribed t and degrees ≤3. This is **not an enumeration of n**. The numbers of compressed candidates before the cut test are 1, 0, 3, 5, 2107 at defects 0, 2, 4, 6, 10; none passes. Cut complements permit checking only masks not containing a single fixed vertex. This proves the lower bound for every even order under the established compression.

## Upper bound: two spanning cycles, with opposite-side crossings distinct

Use two Hamilton cycles on 2h high vertices, partitioned into two groups of h. Each cycle crosses every nontrivial old-vertex cut at least twice, so their union (counting edges with multiplicity) is 4-edge-connected. Subdivide every edge internal to a group exactly once, and leave the cross edges as they are. The final bipartition is the old group plus the other group's subdivision vertices. If there are g cross edges, each side has `n=3h−g/2` vertices and the total reads are `m=8h−g`, by degree sums.

Choose `(h,g)=(a+1,6),(a+1,4),(a+2,8)` in the three residue classes. The code gives two labeled cycles for minimal group sizes 3,2,4 with respectively 6,4,8 total cross edges, all distinct. Extend them to any larger group size by inserting each new high vertex into an internal edge of its color in **each** cycle; this does not change any cross edge. Parallel internal edges become two distinct length-two paths. Thus there are no repeated reads at any even n≥4.

If an even cut separates old high vertices it crosses at least four old edges, hence at least four of their paths. Otherwise, up to complement it contains only subdivision vertices. They are independent degree-two vertices and an even nonempty set contains at least two. This proves the upper bound. The replay also removes every triple of reads through order 20 and checks that what remains is connected or consists of two odd components, exactly the no-even-zero-cut test.

## Replay

```js
function feasible(E){
let count=0,pass=[];
for(let u=0;u<=E;u++)for(let v=0;u+v<=E;v++)for(let s1=0;u+v+2*s1<=E;s1++)for(let s2=0;u+v+2*(s1+s2)<=E;s2++)for(let c=0;u+v+2*(s1+s2+c)<=E;c++){
const t=2*(u+v)+s1+s2+c-E/2;if(t<0||t>Math.min(u*v,3*u,3*v))continue;
const a1=3*v-t,a2=3*u-t;if((a1+c-s1)%2||(a2+c-s2)%2)continue;
const z1=((u+v+s1-s2)/2)&1,z2=((u+v+s2-s1)/2)&1;
if((u+v+s1-s2)%2)continue;
const es=[], d1=Array(u).fill(0),d2=Array(v).fill(0);
function test(){count++;const es2=[...es];for(let i=0;i<c;i++)es2.push([0,1]);for(let i=0;i<u;i++)for(let z=d1[i];z<3;z++)es2.push([1,2+i]);for(let j=0;j<v;j++)for(let z=d2[j];z<3;z++)es2.push([0,2+u+j]);
const k=2+u+v; for(let mask=1;mask<(1<<(k-1));mask++){let parity=((mask&1)?z1:0)+((mask&2)?z2:0);for(let i=2;i<k;i++)parity+=(mask>>i)&1;let b=0;for(const [i,j] of es2)b+=((mask>>i)^(mask>>j))&1;if(b<2||(!(parity&1)&&b<4))return;}
pass.push([u,v,s1,s2,c,t,[...es]]);
}
function go(pos,left){if(left===0){test();return;}if(u*v-pos<left)return;const i=Math.floor(pos/v),j=pos%v;if(d1[i]<3&&d2[j]<3){d1[i]++;d2[j]++;es.push([2+i,2+u+j]);go(pos+1,left-1);es.pop();d1[i]--;d2[j]--;}go(pos+1,left);}
go(0,t);
}
return [E,count,pass.slice(0,30),pass.length];
}
function build(n){
 if(n===2)return [[0,2],[0,2],[0,3],[0,3],[1,2],[1,2],[1,3],[1,3]];
 const a=Math.floor(n/3), r=n%3, h=a+(r===2?2:1);
 const [k,X,Y]= r===1 ? [2,[0,1,2,3],[0,1,3,2]] :
    r===0 ? [3,[0,1,2,3,4,5],[0,1,3,5,2,4]] :
            [4,[0,1,4,5,2,3,6,7],[0,1,2,4,3,5,7,6]];
 let colors=Array.from({length:2*h},(_,v)=>+(v>=h)),edges=[];
 const convert=p=>p.map(v=>v<k?v:h+v-k);
 for(const base of [X,Y]){
  const C=convert(base);
  for(let j=k;j<h;j++)for(let v of [j,h+j]){
   let i=C.findIndex((w,i)=>colors[w]===colors[v]&&colors[C[(i+1)%C.length]]===colors[v]);
   if(i<0)throw Error("no same-color edge");
   C.splice(i+1,0,v);
  }
  for(let j=0;j<C.length;j++){const u=C[j],v=C[(j+1)%C.length];
   if(colors[u]!==colors[v])edges.push([u,v]);else{
    const w=colors.length;colors.push(1-colors[u]);edges.push([u,w],[v,w]);
   }
  }
 }
 if(colors.length!==2*n||colors.reduce((a,b)=>a+b,0)!==n
    ||edges.some(([u,v])=>colors[u]===colors[v]))throw Error("bipartition");
 if(new Set(edges.map(([u,v])=>u<v?u+":"+v:v+":"+u)).size!==edges.length)throw Error("duplicates");
 return edges;
}
function verify(n,E){
 const m=E.length;if(m!==8*Math.floor(n/3)+[2,4,8][n%3])throw Error("size");
 for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let c=b+1;c<m;c++){
  const p=Array.from({length:2*n},(_,i)=>i),rt=i=>{while(p[i]!==i){p[i]=p[p[i]];i=p[i];}return i;};
  for(let k=0;k<m;k++)if(k!==a&&k!==b&&k!==c)p[rt(E[k][0])]=rt(E[k][1]);
  const sizes=new Map();
  for(let i=0;i<2*n;i++){let s=rt(i);sizes.set(s,1+(sizes.get(s)??0));}
  if(sizes.size!==1&&(sizes.size!==2||[...sizes.values()].some(z=>z%2===0)))throw Error("even-cut failure");
 }
}
for(let n=2;n<=20;n+=2)verify(n,build(n));
const out=[0,2,4,6,10].map(feasible);
if(out.some(line=>line[3]))throw Error("cheap compressed solution");
if(out.map(z=>z[1]).join(",")!=="1,0,3,5,2107")throw Error("census");
console.log(out.map(z=>z.slice(0,2)));
```
