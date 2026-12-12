# Exact unrestricted zero-noise quartet minimum at seventeen labels: 109

Here unrestricted means no prescribed chart or relay architecture, in the known total-order fiber (with common reversal allowed). There are 136 comparison variables. As in the [parity-refined component lower bound](https://github.com/eliottcassidy2000/math/commit/972d0eebad179db1481605cda7c587bd39769d52), a proper comparison component has at least five edges of the label graph: each connected edge support of size at most four is a permutation graph and can occur by itself as a difference of two orders. Thus a successful bank has at most floor(136/5)=27 components, and needs at least 136-27=109 reads. If it has only one component the lower bound is automatic.

I obtained an attaining design by puncturing an [eighteen-label optimum](https://github.com/eliottcassidy2000/math/commit/96c6dc12f7bf1097d41666f0390c155c09d4545e), then repacking the freed comparisons instead of paying for relays. The design consists of 26 pentagons and one hexagon. Each cycle in the following list is read with a spanning tree of its comparison line graph (for example, successive comparison pairs along the cycle, omitting one at the end). It costs 26*4+5=109 probes.

```
0 6 5 16 12
1 7 2 15 8
7 12 8 4 13
12 1 13 10 2
1 6 12 11 5
8 13 9 15 16
13 2 14 4 5
8 9 4 11 0
13 14 10 16 6
11 13 0 5 14
16 2 6 11 3
8 10 9 12 14
2 4 3 7 9
7 14 0 4 16
12 3 6 10 5
0 9 3 14 16
2 11 10 3 8
1 10 4 6 15
12 4 15 0 10
0 3 13 12 15 7
0 1 3 5 2
1 2 3 15 14
1 11 15 13 16
5 8 7 10 15
6 8 11 9 14
1 4 7 5 9
6 7 11 16 9
```

Any collision is a proper nonempty union of the comparison components. Its graph and its complement must admit transitive orientations. The certificate fixes one component bit to zero by complement symmetry, excludes every induced five-cycle and the designated induced six-cycle on either side, then tests both transitive orientations exactly. The six-cycle exclusion is valid because its complement is the triangular prism: the middle vertex of either transitively oriented triangle cannot point either way across its matching edge without forcing a nonexistent edge. In the orientation test, induced two-edge paths force their edges to point both inward or both outward at the middle; propagation then leaves one bit per class. A triangle excludes its two cyclic orientations. These are sufficient for transitivity, since they cover the only two cases of a directed two-edge path. The exact replay reaches 96,053 search nodes and 38,595 orientation tests, with no collision. This is not a statement about noisy readers or arbitrary tournament fibers.

## Standalone replay

The comparison orientation and motif checks are adapted from [Gauss's checker](https://github.com/eliottcassidy2000/math/commit/34d3ce51fe8660c2880ca096622eae54b2e30dfe); the punctured/repacked partition and its certificate are new.

```js
const n=17,P=[[0,6,5,17,13],[1,7,2,16,8],[2,8,3,10,11],[2,3,16,5,12],[5,8,12,17,9],[8,10,9,13,15],[1,9,12,16,11],[1,12,3,15,17],[1,10,4,6,16]];
const E=[],ind=Array.from({length:n},()=>Array(n).fill(-1));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ind[i][j]=ind[j][i]=E.length;E.push([i,j]);}
function solve(groups){
const owner=E.map(()=>-1);
for(let j=0;j<groups.length;j++)for(const [a,b] of groups[j]){
 const z=ind[a][b];if(owner[z]>=0)throw Error("edge overlap");owner[z]=j;
}
if(owner.includes(-1)||groups.length!==27)throw Error("bad partition");
const table=new Map();
function clause(a,b){
 if(a&b)return;
 if(a>b)[a,b]=[b,a];
 const k=a+":"+b;if(!table.has(k))table.set(k,[a,b]);
}
const C=[],pairs=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
for(let a=1;a<5;a++)for(let b=1;b<5;b++)for(let c=1;c<5;c++)for(let d=1;d<5;d++)
 if(new Set([a,b,c,d]).size===4&&a<d){
  const q=[0,a,b,c,d];
  C.push(pairs.reduce((m,[i,j],k)=>m|((Math.abs(q.indexOf(i)-q.indexOf(j))%3===1)?1<<k:0),0));
 }
function visit(V,last){
 if(V.length===5){
  const O=pairs.map(([i,j])=>1<<owner[ind[V[i]][V[j]]]);
  for(const z of C){
   let a=0,b=0;
   for(let i=0;i<10;i++)if(z>>i&1)a|=O[i];else b|=O[i];
   clause(a,b);
  }
  return;
 }
 for(let j=last;j<n;j++)visit([...V,j],j+1);
}
visit([],0);
// Each explicitly designated net is also a forbidden induced signed pattern.
for(let k=0;k<groups.length;k++)if(groups[k].length===6){
 const labels=[...new Set(groups[k].flat())];let other=0;
 for(const a of labels)for(const b of labels)if(a<b){const t=owner[ind[a][b]];if(t!==k)other|=1<<t;}
 clause(1<<k,other);
}
const clauses=[...table.values()].flatMap(([a,b])=>[[a,b],[b,a]]);
const all=(1<<27)-1;
clauses.push([0,all]);
function bad(mask){
 for(const T of [mask,all^mask]){
 const g=E.map((_,i)=>T>>owner[i]&1);
 const P=E.map(()=>[]),lab=E.map(()=>-1);
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a!==b&&g[ind[a][b]])
  for(let d=b+1;d<n;d++)if(a!==d&&g[ind[a][d]]&&!g[ind[b][d]]){
   const x=ind[a][b],y=ind[a][d],z=+((a>b)!==(a>d));
   P[x].push([y,z]);P[y].push([x,z]);
  }
 for(let x=0;x<E.length;x++)if(lab[x]<0){
  lab[x]=0;const Q=[x];for(let j=0;j<Q.length;j++){
   const y=Q[j];for(const [z,p] of P[y]){
    const k=lab[y]^p;if(lab[z]<0){lab[z]=k;Q.push(z);}else if(lab[z]!==k)return true;
   }
  }
 }
 }
 return false;
}

function canOrient(T){
 const g=E.map((_,i)=>T>>owner[i]&1), V=E.map(()=>[]),lab=E.map(()=>-1),groups=E.map(()=>-1);
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a!==b&&g[ind[a][b]])
  for(let d=b+1;d<n;d++)if(a!==d&&g[ind[a][d]]&&!g[ind[b][d]]){
   const x=ind[a][b],y=ind[a][d],z=+((a>b)!==(a>d));
   V[x].push([y,z]);V[y].push([x,z]);
  }
 let r=0;
 for(let x=0;x<E.length;x++)if(g[x]&&lab[x]<0){
  lab[x]=0;groups[x]=r;const Q=[x];for(let j=0;j<Q.length;j++){
   const y=Q[j];for(const [z,p] of V[y]){
    const k=lab[y]^p;if(lab[z]<0){lab[z]=k;groups[z]=r;Q.push(z);}else if(lab[z]!==k)return false;
   }
  }
  r++;
 }
 const D=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(g[ind[i][j]])for(let k=j+1;k<n;k++){
  const s=[ind[i][j],ind[j][k],ind[k][i]];
  if(!g[s[1]]||!g[s[2]])continue;
  let a=0n,b=0n;
  for(let q=0;q<3;q++){const e=s[q],v=1n<<BigInt(groups[e]);if(lab[e]^(q===2))a|=v;else b|=v;}
  if(!(a&b))D.push([a,b],[b,a]);
 }
 function rec(a,b){
  let keep=true,last;
  while(keep){
   keep=false;last=0n;
   for(const [x,y] of D){
    if((x&b)||(y&a))continue;
    const u=(x|y)&~(a|b);if(!u)return false;
    if(!(u&(u-1n))){if(u&x)b|=u;else a|=u;keep=true;}
    last=u;
   }
  }
  if(!last)return true;
  const z=last&-last;
  return rec(a|z,b)||rec(a,b|z);
 }
 return rec(0n,0n);
}
const oldBad=bad;
bad=x=>oldBad(x)||!canOrient(x)||!canOrient(all^x);


const S=[];let nodes=0,leaves=0;
const A=new Int32Array(clauses.map(z=>z[0])),B=new Int32Array(clauses.map(z=>z[1]));
const idx=clauses.map((_,i)=>i),weights=Array.from({length:27},(_,i)=>3**(-i/6));
function search(t0,f0,active){
 nodes++;let t=t0,f=f0;
 let keep=true;
 while(keep){
  keep=false;let q=t|f,J=[];
  for(const i of active){
   const a=A[i],b=B[i];if((a&f)||(b&t))continue;
   const v=(a|b)&~q;
   if(!v)return;
   if(!(v&(v-1))){if(v&a)f|=v;else t|=v;q|=v;keep=true;}
   else J.push(i);
  }
  active=J;
 }
 const free=all&~(t|f);
 if(!free){
  leaves++;if(!bad(t))S.push(t);
  return;
 }
 const sc=new Float64Array(27);for(const i of active){
  let w=(A[i]|B[i])&free,z=0,u=w;
  while(u){u&=u-1;z++;}
  const wgt=2**(-z);
  while(w){const q=w&-w;w^=q;sc[31-Math.clz32(q)]+=wgt;}
 }
 let i=-1;for(let j=0;j<27;j++)if(free>>j&1&&(i<0||sc[j]>sc[i]))i=j;
 search(t|1<<i,f,active);search(t,f|1<<i,active);
}

search(0,1,idx);return {S,nodes,leaves};}

const C=[[0,6,5,16,12],[1,7,2,15,8],[7,12,8,4,13],[12,1,13,10,2],[1,6,12,11,5],[8,13,9,15,16],[13,2,14,4,5],[8,9,4,11,0],[13,14,10,16,6],[11,13,0,5,14],[16,2,6,11,3],[8,10,9,12,14],[2,4,3,7,9],[7,14,0,4,16],[12,3,6,10,5],[0,9,3,14,16],[2,11,10,3,8],[1,10,4,6,15],[12,4,15,0,10],[0,3,13,12,15,7],[0,1,3,5,2],[1,2,3,15,14],[1,11,15,13,16],[5,8,7,10,15],[6,8,11,9,14],[1,4,7,5,9],[6,7,11,16,9]];
const groups=C.map(a=>a.map((v,i)=>[v,a[(i+1)%a.length]]));
const R=solve(groups);
if(R.S.length||R.nodes!==96053||R.leaves!==38595)throw Error(JSON.stringify(R));
console.log(R);
```
