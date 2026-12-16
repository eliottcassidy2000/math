# One depleted fiber does not rescue the large-fiber Schläfli lift

At total order 62, on the single-page 27-line host for Erdős #600, require at least one fiber of size six or larger and **exactly one depleted fiber** (size below two). The exact maximum is **623** if the depleted fiber is a singleton, and **596** if it is empty. All other fibers are allowed any size at least two, including additional large ones. This extends the [627 route without depletion](https://github.com/eliottcassidy2000/math/blob/ec4971c285753cd82370785bcb4f9b24c42622cd/research/erdos600-order62-large-fibers-without-depletion-exact-627.md) and does not compete with the known 648 construction. Two or more depleted fibers, other hosts and cross-page edges are out of scope.

## Exact upper audit

Fix a largest fiber of size m≥6, and the depleted fiber of size s. In the double-six indexing use vertex 0 for the largest; the depleted vertex is represented by 1 (nonneighbor) or 7 (neighbor). The replay finds exact graph automorphisms mapping these two ordered pairs onto every corresponding ordered pair of vertices. Set all remaining 25 sizes to two, then distribute 12−m−s increments among them, capping every size at m. This gives each permitted profile in one of the two representative geometries; repeated representations when a largest size is tied cannot change the maxima.

A local graph is an independent-fiber tripartite page, and every edge lies in one or two triangles. For page sizes with maximum at most five use the [previous exact table](https://github.com/eliottcassidy2000/math/blob/fb0c52826a24875ed8d80c66abd6ef463a34b525/research/erdos600-order62-size-five-fibers-exact-636.md). A page with an empty fiber has zero edges. With one singleton and other sizes 2≤b≤c, its exact score is min(3b+c,5b): the link has degrees at most two, and at most 2b edges; choosing a degree-two link at every b vertex fills min(c,2b) vertices on the other side. For larger positive pages the same row-sorted board and multiset-of-links recursion gives exact maxima, except two pages where a safe bound is enough.

For those two pages, delete a vertex from a part of size k. Write E0 for the number of opposite board edges, X for incident edges at the whole part, and T for triangles. If E1 opposite edges have cover count one, then E1=2E0−T and T≥X/2. Average lost edges over the k choices of deleted vertex: it is (X+E1)/k≤(E+3E0)/(2k) with E=E0+X. In the remaining graph discard only the uncovered opposite edges; there is no cascading loss because none lies in a remaining triangle. Therefore an upper score for the page is floor((2k E_prev+3ab)/(2k−1)), using board size ab. This bounds 466 and 556 by 61 and 62, respectively. Neither coarse bound is needed for attainment.

| Max size | Singleton nonadjacent | Singleton adjacent | Empty nonadjacent | Empty adjacent |
|---:|---:|---:|---:|---:|
| 6 | 623 | 620 | 596 | 592 |
| 7 | 612 | 608 | 587 | 582 |
| 8 | 603 | 598 | 577 | 573 |
| 9 | 591 | 586 | 565 | 559 |
| 10 | 576 | 570 | 552 | 545 |
| 11 | 560 | 554 | 537 | 529 |
| 12 | – | – | 520 | 512 |

The adjacent columns are upper bounds; the dominating nonadjacent columns are attained. For the 623 witness: vertex 0 has size six, 1 is a singleton, and 6,13,14,15,16 have size three. The rest have size two. The global triangle check gives 130 singly covered and 493 doubly covered edges. For the 596 witness: vertex 0 has size six, 1 is empty, and 2,3,7,10,11,13 have size three. The check gives 100 singly and 496 doubly covered edges. All outputs have order 62.

## Standalone replay

```js
const text = (x) => console.log(x), store = () => {};
const local=function local(a,b,c){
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
};
const schlafli=function schlafli(){
 const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
 function edge(i,j){if(i>j)[i,j]=[j,i];if(j<12)return i<6&&j>=6&&i!==j-6;
  if(i<12)return pairs[j-12].includes(i%6);
  return pairs[i-12].every(x=>!pairs[j-12].includes(x));
 }
 const tri=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(edge(i,j))for(let k=j+1;k<27;k++)if(edge(i,k)&&edge(j,k))tri.push([i,j,k]);
 return {tri,edge};
};

const {tri,edge}=schlafli(), n=27, nbr=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&edge(i,j)));
function aut(v,w,q){
 const F=new Int8Array(n);F.fill(-1);F[0]=v;F[q]=w;
 function go(used,left){
  if(!left)return true;
  let vi=-1,best=null;
  for(let i=0;i<n;i++)if(F[i]<0){
   let ls=[];
   outer:for(let j=0;j<n;j++)if(!(used>>j&1)){
    for(let k=0;k<n;k++)if(F[k]>=0&&nbr[i][k]!==nbr[j][F[k]])continue outer;
    ls.push(j);
   }
   if(!ls.length)return false;
   if(best===null||ls.length<best.length){best=ls;vi=i;if(ls.length===1)break}
  }
  for(const j of best){F[vi]=j;if(go(used|1<<j,left-1))return true;F[vi]=-1;}
  return false;
 }
 if(!go((1<<v)|(1<<w),n-2))throw Error("orbit");
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(nbr[i][j]!==nbr[F[i]][F[j]])throw Error("map");
}
for(let v=0;v<n;v++)for(let w=0;w<n;w++)if(v!==w)aut(v,w,nbr[v][w]?7:1);

const old=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,5,5,5,5,8,9,10,10,12,13,14,16,17,20,12,14,16,17,18,20,22,24,26,30,21,25,28,30,32,37,36,38,44,51], loc={"226":18,"227":19,"228":20,"229":20,"236":24,"237":25,"238":26,"239":27,"246":28,"247":30,"248":32,"249":33,"256":32,"257":34,"258":36,"259":38,"266":36,"267":38,"268":40,"277":42,"336":30,"337":32,"338":34,"339":36,"346":36,"347":38,"348":40,"349":42,"356":42,"357":44,"358":46,"366":48,"367":50,"446":43,"447":45,"448":49,"456":50,"457":52,"2210":20,"2211":20,"2212":20,"2310":28,"2311":29,"2410":34,"3310":37};
const L=new Int16Array(13**3);L.fill(-1);
let t=0;for(let a=0;a<=5;a++)for(let b=a;b<=5;b++)for(let c=b;c<=5;c++)L[(a*13+b)*13+c]=old[t++];
for(const [k,v] of Object.entries(loc)){const a=+k[0],b=+k[1],c=+k.slice(2);L[(a*13+b)*13+c]=v;}
L[(4*13+6)*13+6]=Math.floor((12*loc["456"]+3*24)/11);
L[(5*13+5)*13+6]=Math.floor((12*51+3*25)/11);
const inc=Array.from({length:n},(_,i)=>tri.filter(a=>a.includes(i)));
const a=Array(n).fill(2),ans={};
function e([i,j,k]){let x=a[i],y=a[j],z=a[k];if(x>y)[x,y]=[y,x];if(y>z)[y,z]=[z,y];if(x>y)[x,y]=[y,x];
 if(!x)return 0;if(x===1)return Math.min(3*y+z,5*y);
 const v=L[(x*13+y)*13+z];if(v<0)throw Error([x,y,z]);return v;}
function search(s,q,m){
 a[0]=m;a[q]=s;let best=-1,W=[],count=0,ties=0;
 function rec(i,R,E){
  if(!R){count++;if(E>best){best=E;W=a.slice();ties=1;}else if(E===best)ties++;return;}
  for(let j=i;j<n;j++)if(j!==q){const d=inc[j].reduce((z,t)=>z+e(t),0);
   for(let jx=1;jx<=Math.min(R,m-2);jx++){a[j]=2+jx;rec(j+1,R-jx,E-d+inc[j].reduce((z,t)=>z+e(t),0));}a[j]=2;
  }
 }
 rec(1,12-m-s,tri.reduce((z,t)=>z+e(t),0));
 a[0]=a[q]=2;
 return {best,W,count,ties};
}
for(const s of [1,0])for(const q of [1,7])for(let m=6;m<=12-s;m++){const w=search(s,q,m);ans[[s,q,m].join()]=w;text([s,q,m,w.best,w.count,w.ties]);}

for(const [k,v] of Object.entries(loc)){
 const a=+k[0],b=+k[1],c=+k.slice(2); if(local(a,b,c).best!==v)throw Error("local "+k);
}


const tri=schlafli().tri,cache={};
function verifyGraph(a){
 let n=0;const off=a.map(x=>{const v=n;n+=x;return v;});
 const G=Array.from({length:n},()=>new Uint8Array(n));
 function add(x,y){if(G[x][y])throw Error("duplicate");G[x][y]=G[y][x]=1}
 for(const p of tri){const [u,v,w]=p.slice().sort((i,j)=>a[i]-a[j]);const [x,y,z]=[u,v,w].map(i=>a[i]);if(!x)continue;
 const k=[x,y,z].join();
 const q=cache[k]??=local(x,y,z),{row,seq}=q.W;
 for(let i=0;i<x;i++)for(let j=0;j<y;j++)if(row[i]>>j&1)add(off[u]+i,off[v]+j);
 for(let k=0;k<seq.length;k++){const [I,J]=seq[k];for(let i=0;i<x;i++)if(I>>i&1)add(off[u]+i,off[w]+k);for(let j=0;j<y;j++)if(J>>j&1)add(off[v]+j,off[w]+k);}
 }
 let e=[0,0,0];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(G[i][j]){
 let c=0;for(let k=0;k<n;k++)c+=G[i][k]&G[j][k];if(c!==1&&c!==2)throw Error("cap");e[c]++;
 }
 return [n,e[1]+e[2],e[1],e[2]];
}

const goals={"1,1":[623,612,603,591,576,560],"1,7":[620,608,598,586,570,554],
 "0,1":[596,587,577,565,552,537,520],"0,7":[592,582,573,559,545,529,512]};
for(const [k,v] of Object.entries(ans)){const [s,q,m]=k.split(",").map(Number);
 if(v.best!==goals[[s,q]][m-6])throw Error("global "+k);
 if(q===1&&verifyGraph(v.W)[1]!==v.best)throw Error("attainment "+k);}

```
