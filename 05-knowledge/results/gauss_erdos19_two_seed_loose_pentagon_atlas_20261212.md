# Two seeds cover every odd loose pentagon in the common-shift model

2026-12-12. [Kaczynski’s eight-seed construction](https://github.com/eliottcassidy2000/math/commit/10b1882e38593ea43ba3d26eb8535dcbf949efb2) and [Hardy’s five-row subcover](https://github.com/eliottcassidy2000/math/commit/02cfed77edd897ccdfbe4f65ae960ecf779ea3f6) use a specified catalogue. Moving outside it gives **two seeds**, and two is exact for the single-step common-shift model with 3/5 seed sizes. This does not restrict arbitrary constructions or claim a new family of Erdos #19 hypergraphs beyond the pentagons already covered.

## One all-triple seed grows four positions

Use labels 0 through 9 and the following edges and colors in cyclic order:
```
edge       color  gap pair
{0,4,9}      9    (0,10)
{4,5,3}      8    (1,8)
{5,2,7}      9    (0,10)
{2,6,1}      7    fixed
{6,0,8}      8    (1,8)
```
Colors on adjacent edges are distinct and differ by less than 10. At each label x in a large edge of color c, its reflection c−x belongs to one of the large edges containing x (possibly the original edge). This certifies no conflict with the ordinary-pair coloring by sums modulo the ambient order. Directly, the only additional condition for (1,8) beyond (0,10) is that label 0 always reflects into {8,9}, and labels 8 and 9 always reflect to 0. This is true in the five rows: 0 is only in the first and fifth edges and 8 and 9 are private to those two. All other reflected endpoints are in [1,8). Thus both gap pairs give every old pair the same shift. The intervals are nested and the coincident-gap ordering puts each edge’s two new runs in reverse order on opposite sides. Any four independently chosen even increments are allowed.

Any target with at least one triple can rotate to put a triple in position 4; the other sizes are then arbitrary odd integers ≥3. Targets with no triples are covered by the existing all-growable 55555 seed. No induction on intermediate charts is needed. The direct replay includes 4,096 different literal inflations of the new template.

## Exact model lower bound

A single seed covering all targets must start at 33333, since no growth shrinks an edge. To cover a target with every size at least 5 in a single common-shift inflation it would then need a valid gap color on every edge. We enumerate every all-triple seed as follows. Choose five labels A₀,…,A₄ for the junctions and five more B₀,…,B₄ for private labels, forming E_i={A_i,A_{i+1},B_i}. Every loose triple pentagon has this form. Break dihedral duplication by taking A₀ to be the smallest junction and A₁<A₄. At the private label B_i its reflection must be in its own edge, so the only possible colors are B_i+e with e in E_i. Test the other two reflection requirements directly, then test adjacent colors and all integer gaps 0≤a≤b≤10. This includes coincident gaps. There are 1,942 legal tables after dihedral normalization. Their numbers by count of growable positions 0,1,2,3,4,5 are 988,460,458,16,20,0. This proves that one seed cannot suffice in this model. It does not exclude changing the insertion rule, switching to a different seed during growth, or using non-common color shifts.

This search uses unreduced integer color readouts satisfying the ordinary reflection condition, as in the original atlas. It does not enumerate modular schemes that rely on wrap at an old label.

## Exhaustive replay
```js
const n=10,k=5,A=Array.from({length:n},(_,i)=>i),hist={},bestByMask={};let seeds=0,perm=0;
function test(){
 perm++; // Dihedral and reversal of the label coordinate.
 if(A[0]>A[1]||A[0]>A[2]||A[0]>A[3]||A[0]>A[4]||A[1]>A[4])return;
 const E=Array.from({length:k},(_,i)=>[A[i],A[(i+1)%k],A[k+i]]),U=Array(n).fill(0);
 for(const e of E){const mask=e.reduce((m,x)=>m|1<<x,0);for(const x of e)U[x]|=mask;}
 const C=E.map(e=>e.map(y=>e[2]+y).filter(c=>e.every(x=>c-x>=0&&c-x<n&&((U[x]>>(c-x))&1))));
 if(C.some(q=>!q.length))return;
 const v=[];
 function rec(i){
  if(i===k){
   if(v[0]===v[k-1]||Math.abs(v[0]-v[k-1])>=n)return;
   seeds++;let mask=0; const P=E.flatMap((e,i)=>e.map(x=>[x,v[i]-x]));
   const good=[];
   for(let a=0;a<=n;a++)for(let b=a;b<=n;b++){
    if(P.every(([x,y])=>+(x>=a)+ +(x>=b)+ +(y>=a)+ +(y>=b)===2))good.push([a,b]);
   }
   for(let j=0;j<k;j++)if(good.some(([a,b])=>a+b-1===v[j]))mask|=1<<j;
   hist[mask]=(hist[mask]||0)+1;
   bestByMask[mask]??=[E,v.slice(),good];
   return;
  }
  for(const c of C[i])if(!i||(c!==v[i-1]&&Math.abs(c-v[i-1])<n)){v.push(c);rec(i+1);v.pop();}
 }
 rec(0);
}
function walk(i){if(i===n)return test();for(let j=i;j<n;j++){[A[i],A[j]]=[A[j],A[i]];walk(i+1);[A[i],A[j]]=[A[j],A[i]];}}
walk(0);
const tally=[0,0,0,0,0,0];for(const [s,c] of Object.entries(hist)){let v=+s,p=0;while(v){v&=v-1;p++;}tally[p]+=c;}
if(seeds!==1942||perm!==3628800||tally.join()!=="988,460,458,16,20,0")throw Error("census");
console.log({seeds,perm,tally});
```

## Literal inflation replay
```js
function check(E,C,n){
 const k=E.length,U=Array.from({length:n},(_,i)=>new Set([i]));
 for(const e of E)for(const x of e)for(const y of e)U[x].add(y);
 if(new Set(E.flat()).size!==n)throw Error("coverage");
 for(let i=0;i<k;i++){
  if(new Set(E[i]).size!==E[i].length||E[i].some(x=>x<0||x>=n||!U[x].has(C[i]-x)))throw Error("reflection");
  let ports=[];
  for(let j=0;j<k;j++)if(j!==i){
   const meets=E[i].filter(x=>E[j].includes(x));
   const adj=j===(i+1)%k||i===(j+1)%k;
   if(meets.length!==+adj)throw Error("incidence");
   if(adj){ports.push(meets[0]);const d=Math.abs(C[i]-C[j]);if(!d||d>=n)throw Error("color");}
  }
  if(ports[0]===ports[1])throw Error("socket");
 }
}
function grow(E,G,h){
 const k=E.length,n=E.flat().length-k,out=Array.from({length:k},()=>[]);
 const order=G.map((g,i)=>i).filter(i=>G[i]).sort((i,j)=>G[i][0]-G[j][0]||G[j][1]-G[i][1]||i-j);
 for(let t=1;t<order.length;t++){const A=G[order[t-1]],B=G[order[t]];
  if(A[0]>B[0]||A[1]<B[1])throw Error("not nested");
 }
 let x=0,old=[];
 const emit=i=>{for(let t=0;t<h[i];t++)out[i].push(x++);};
 for(let gap=0;gap<=n;gap++){
  for(const i of order)if(G[i][0]===gap)emit(i);
  for(const i of [...order].reverse())if(G[i][1]===gap)emit(i);
  if(gap<n)old[gap]=x++;
 }
 return [E.map((e,i)=>[...e.map(t=>old[t]),...out[i]]),x];
}


const E=[[0,4,9],[4,5,3],[5,2,7],[2,6,1],[6,0,8]], C=[9,8,9,7,8];
const G=[[0,10],[1,8],[0,10],null,[1,8]];let checks=0;
const h=[0,0,0,0,0];
function rec(i){if(i===5){const [F,N]=grow(E,G,h);check(F,C.map(c=>c+N-10),N);if(F.some((e,j)=>e.length!==3+2*h[j]))throw Error("size");checks++;return;}
for(let t=0;t<=(G[i]?7:0);t++){h[i]=t;rec(i+1);}
}
rec(0);
if(checks!==4096)throw Error("count");console.log({checks});
```
