# A size-five fiber costs 12 edges in the order-62 Schläfli lift

**Proved, scoped to the single-page lift.** At total order 62, allowing sizes 0 through 5 on the 27-line Schläfli host does not improve the known 648-edge cap-two construction. In fact the maximum with **at least one size-five fiber is exactly 636**. Every edge in the displayed witness belongs to one or two triangles. This rules out one construction lane for [Erdős #600](https://www.erdosproblems.com/600); it neither proves strict comparison at order 62 nor settles the asymptotic problem.

## Local page ledger

The 27-line graph has parameters (27,10,1,5). Its 45 triangles are the old pages, each old edge belongs to one, and each vertex belongs to five. In this model fibers are independent sets, we place a cap-two tripartite mask on each old page, and no edge crosses outside the old page support. The global score is the sum of the local page scores.

On sizes i,j,k put P=ij+ik+jk−2(i+j+k)+12. The old local scores for sizes 2–4 equal P except that 233 adds one. A zero makes the score zero. With a singleton and other sizes j≤k the score is at most min(3j+k,5j): the opposite edges form a bipartite graph of maximum degree two with no isolated used vertices; sum its edge count and its used vertices. For pages with a size five the exact nonzero rows are:

| Sizes | 115 | 125 | 135 | 145 | 155 | 225 | 235 | 245 | 255 | 335 | 345 | 355 | 445 | 455 | 555 |
| -- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |
| Score | 5 | 10 | 14 | 17 | 20 | 17 | 22 | 26 | 30 | 28 | 32 | 37 | 38 | 44 | 51 |

The first 14 entries have a complete exact scan below. Fix the board on the first two fibers up to row and column permutations. Each vertex in the third fiber chooses an induced bipartite link with all used degrees 1 or 2 (or is isolated). Choose a multiset of these links; every original board edge must be covered once or twice. The recursion enumerates precisely these choices. The 555 entry is the [previous exact five-fiber certificate](https://github.com/eliottcassidy2000/math/blob/8b9d5de7a4a249d0a22009775d317ae6d3b6a298/research/erdos600_uneven_81_vertex_lift_and_exact_five_fiber_mask_20261214.md).

Write a,b,c,d for counts of sizes 0,1,5,4 respectively *on a page*, and measure penalty from P plus the 233 bonus. The local table proves that this penalty is at least each of
```
2a + b + c − 3 binom(a,2)c
5a + b + c − 6 binom(a,2) − 3 binom(a,2)c − 2abc
```
plus cd+binom(c,2) in either case. The two negative corrections are named exceptional pages 005 and 015, not a penalty paid independently by every zero pair.

## Global bound and the three exceptional profiles

Now let a,b,c,d be the corresponding *global* counts and y,x the counts of sizes 3 and 2. Balance gives y=8+2a+b−3c−2d and x=27−a−b−c−d−y. For a subset of n old vertices the spectral edge bounds are
```
ceil((5n²−45n)/18) ≤ e(n-subset) ≤ U(n)=min(binom(n,2),floor(n(n+3)/6)).
```
They follow from eigenvalues −5 and 1 on the orthogonal complement of constants. The quadratic sum in P is the Rayleigh quotient of the vector (size−2) divided by two, so its upper bound is floor(64/6+(4a+b+y+4d+9c)/2). The 233 bonuses cost an edge between size-threes and a page on a size-two, hence are at most min(45,5x,U(y)).

A 005 page uses one zero-zero edge, a page through a five, and two zero-five edges. Its count J is at most min(U(a),5c,floor(ac/2)). The count T of 015 pages is at most min(ab,ac,bc,5a,5b,5c). Subtracting the larger of the two global penalties (using these upper bounds for the exceptional terms), and temporarily dropping the extra five-four and five-five charge, gives at most 636 for all but three of the 3,250 feasible count tuples with c≥1:

| a,b,c,d,y,x | First bound | Additional restriction |
| :--- | ---: | :--- |
| 0,0,1,0,5,21 | 638 | marked neighborhood calculation below |
| 0,1,1,0,6,19 | 637 | the singleton pays at least two extra |
| 13,0,7,6,1,0 | 637 | there are at least two marked edges involving a five |

For the singleton profile, only the 133 page through the singleton attains its basic charge. The five pages there form disjoint pairs of neighbors, so six size-threes can pay for at most three such pages. For the many-zero profile, the 14 nonempty vertices induce at least 20 edges. The seven non-five vertices induce at most 11; the single size-three touches at most seven fives. At least two edges are therefore five-four or five-five, each charged by the omitted term.

For the one-five/no-depletion profile let v be the five, S the five size-three vertices, r the number of S-neighbors of v, and g the number of old pages with v and two vertices of S. The exact score is
```
615 + 2 e(S) + 3r − 3 triangles(S) − g .
```
If r≤3, e(S)≤6 yields 636. If r=4, the four neighbors induce a matching; the lone vertex of S not adjacent to v cannot meet both ends of any matched pair, as that would put that edge in two old triangles. Thus e(S)≤4 and the score is at most 635. If r=5, all five vertices lie in a matching, so e(S)=g≤2 and the score is at most 632.

## Attainment and scope

In the double-six order (a₀,…,a₅,b₀,…,b₅ and then lexicographically ordered pairs), give vertex 0 size five and vertices 1,2,9,10,11 size three. All others have size two. The exact page histogram is 24·222, 10·223, 2·225, 6·233, 3·235, giving **636**. The replay assembles the graph and counts **84 singly covered and 552 doubly covered edges**. Together with the [0-through-4 result](https://github.com/eliottcassidy2000/math/blob/8b9d5de7a4a249d0a22009775d317ae6d3b6a298/research/hardy_erdos600_order62_zero_through_four_fiber_ceiling_20261214.md), this proves the unrestricted-within-template ceiling 648 for sizes up to five. A size-six fiber, a different host, or cross-page repair is still possible.

```js
function local(a,b,c){
 const P=1<<b,Q=1<<a, pop=Array.from({length:1<<Math.max(a,b)},(_,i)=>i?0:0);for(let k=1;k<pop.length;k++)pop[k]=pop[k>>1]+(k&1);
 const col=[];function perm(a,mask){if(a.length===b){col.push(a);return;}for(let i=0;i<b;i++)if(!(mask>>i&1))perm([...a,i],mask|1<<i);}perm([],0);
 const maps=col.map(pi=>Array.from({length:P},(_,r)=>pi.reduce((a,i,j)=>a+((r>>i&1)<<j),0)));
 const key=A=>A.reduce((x,y)=>x*P+y,0);let best=0,W=null,boards=0,forks=0;
 const row=[];
 function board(){
  const e=row.reduce((z,x)=>z+pop[x],0);if(!e||e+Math.min(c*(a+b),4*e)<=best)return;
  const A=key(row);for(const h of maps)if(key(row.map(x=>h[x]).sort((x,y)=>x-y))<A)return;
  boards++;
  let all=row.reduce((x,y,i)=>x|(y<<(b*i)),0),L=[];
  for(let x=1;x<Q;x++)for(let y=1;y<P;y++){
   let edges=0, once=0, twice=0,ok=true;
   for(let i=0;i<a;i++)if(x>>i&1){
    let z=row[i]&y;if(pop[z]<1||pop[z]>2||twice&z){ok=false;break;}
    edges|=z<<(i*b);twice|=once&z;once|=z;
   }
   if(ok&&once===y)L.push([pop[x]+pop[y],edges,x,y]);
  }
  if(!L.length)return;
  L.sort((x,y)=>y[0]-x[0]);
  let suf=new Int32Array(L.length+1);for(let i=L.length-1;i>=0;i--)suf[i]=suf[i+1]|L[i][1];
  const seq=[];
  function rec(i,k,s,U,V){
   forks++;
   if((all&~(U|suf[i]))!==0)return;
   if(U===all&&e+s>best){best=e+s;W={row:[...row],seq:seq.map(i=>L[i].slice(2))};}
   if(!k)return;
   for(let j=i;j<L.length;j++){
    const [d,B]=L[j];if(e+s+k*d<=best)break;
    if(V&B)continue;
    seq.push(j);rec(j,k-1,s+d,U|B,V|(U&B));seq.pop();
   }
  }
  rec(0,c,0,0,0);
 }
 function go(i,n){
  if(i===a){board();return;}
  for(let j=n;j<P;j++){row.push(j);go(i+1,j);row.pop();}
 }
 go(0,0);return {a,b,c,best,W,boards,forks};
}
function schlafli(){
 const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
 function edge(i,j){if(i>j)[i,j]=[j,i];if(j<12)return i<6&&j>=6&&i!==j-6;
  if(i<12)return pairs[j-12].includes(i%6);
  return pairs[i-12].every(x=>!pairs[j-12].includes(x));
 }
 const tri=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(edge(i,j))for(let k=j+1;k<27;k++)if(edge(i,k)&&edge(j,k))tri.push([i,j,k]);
 return {tri,edge};
}

const bin=n=>n*(n-1)/2;
const up=n=>Math.min(bin(n),Math.floor(n*(n+3)/6));
const low=n=>Math.max(0,Math.ceil((5*n*n-45*n)/18));
const printed=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,5,5,5,5,8,9,10,10,12,13,14,16,17,20,12,14,16,17,18,20,22,24,26,30,21,25,28,30,32,37,36,38,44,51];
let at=0;
for(let i=0;i<=5;i++)for(let j=i;j<=5;j++)for(let k=j;k<=5;k++){
 const s=""+i+j+k,e=printed[at++];
 if(i>0&&k===5&&s!=="555"&&local(i,j,k).best!==e)throw Error("local:"+s);
 const V=[i,j,k],p=i*j+i*k+j*k-2*(i+j+k)+12;
 const [a,b,d,c]=[0,1,4,5].map(x=>V.filter(y=>x===y).length);
 const q=p+(s==="233"?1:0)-e;
 if(q<Math.max(2*a+b+c-3*bin(a)*c,5*a+b+c-6*bin(a)-3*bin(a)*c-2*a*b*c)+c*d+bin(c))throw Error("penalty:"+s);
}
let n=0,hi=[];
for(let a=0;a<=27;a++)for(let b=0;a+b<=27;b++)for(let c=1;a+b+c<=27;c++)for(let d=0;a+b+c+d<=27;d++){
 const y=8+2*a+b-3*c-2*d,x=27-a-b-c-d-y;
 if(x<0||y<0)continue;n++;
 const J=Math.min(up(a),5*c,Math.floor(a*c/2)), T=Math.min(a*b,a*c,b*c,5*a,5*b,5*c);
 const Z=Math.max(10*a+5*b+5*c-3*J,25*a+5*b+5*c-6*up(a)-3*J-2*T);
 const H=620+Math.floor((64+3*(4*a+b+y+4*d+9*c))/6)+Math.min(45,5*x,up(y))-Z;
 if(H>636)hi.push([a,b,c,d,y,x,H].join());
}
if(n!==3250||hi.sort().join(";")!==["0,0,1,0,5,21,638","0,1,1,0,6,19,637","13,0,7,6,1,0,637"].sort().join(";"))throw Error("count profiles");
if(low(14)-up(7)-7<2||5-Math.floor(6/2)<2)throw Error("profile sharpeners");

const {tri}=schlafli(), S=new Set([1,2,9,10,11]);
const size=Array.from({length:27},(_,i)=>i===0?5:S.has(i)?3:2);
let off=0;
const ix=size.map(n=>{let x=off;off+=n;return x;}), cache=new Map;
const G=Array.from({length:off},()=>new Uint8Array(off));
function add(i,j){if(G[i][j])throw Error("duplicate");G[i][j]=G[j][i]=1;}
for(const t of tri){
 const [u,v,w]=t.slice().sort((i,j)=>size[i]-size[j]), [a,b,c]=[u,v,w].map(i=>size[i]),s=""+a+b+c;
 if(!cache.has(s))cache.set(s,local(a,b,c).W);
 const {row,seq}=cache.get(s);
 for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(row[i]>>j&1)add(ix[u]+i,ix[v]+j);
 for(let k=0;k<seq.length;k++){
  const [x,y]=seq[k];
  for(let i=0;i<a;i++)if(x>>i&1)add(ix[u]+i,ix[w]+k);
  for(let j=0;j<b;j++)if(y>>j&1)add(ix[v]+j,ix[w]+k);
 }
}
let E=0;const g=[0,0,0];
for(let i=0;i<off;i++)for(let j=i+1;j<off;j++)if(G[i][j]){
 E++;let s=0;for(let k=0;k<off;k++)s+=G[i][k]&G[j][k];if(s<1||s>2)throw Error("triangle cap");g[s]++;
}
if(off!==62||E!==636)throw Error("actual graph");

console.log({order:off,size:E,coverage:g.slice(1),exceptional:hi});
```
