# Sixteen nonroot labels need exactly 97 signed rooted quartet reads

This is the known total-order fiber, up to common reversal. It is not a claim about arbitrary tournament fibers or noisy reads.

## Lower bound

There are 120 binary comparison variables. Each signed rooted quartet gives the relative sign of two incident comparisons. Think of these observations as edges of a graph whose vertices are comparison variables. All variables in a connected component are tied up to one sign. For a successful bank, any proper component must be a non-permutation graph on the order labels: otherwise it is the discordance graph of two orders that agree on all the reads. Components on at most four comparison edges cannot obstruct, and the only connected five-edge obstruction is a pentagon; see [the parity-refined lower bound](https://github.com/eliottcassidy2000/math/commit/972d0eebad179db1481605cda7c587bd39769d52). So 24 components would all have to be pentagons. Their union would have even degree at every label, whereas K16 has degree 15. Thus there are at most 23 components and at least 120−23=97 observations. A one-component bank also obeys this lower bound.

## Attainment by double puncture

Delete labels 8 and 10 of [Euler's 18-label optimum](https://github.com/eliottcassidy2000/math/commit/96c6dc12f7bf1097d41666f0390c155c09d4545e) and relabel the remaining vertices in increasing order, starting at zero. Keep all 16 intact components: the two intact nets and 14 pentagons. The freed comparisons are repacked as six additional pentagons and an eight-edge connected component. The latter is the cycle 4–7–6–15–10–4 with the path 7–2–9 and the edge 6–8 attached. This is a different residual architecture from the unsuccessful single-net and star construction.

The explicit partition is in the replay below. Read a spanning tree of the line graph of each component. This costs 20·4+2·5+7=97; every tree edge compares two incident edges and is therefore a physical quartet. The incidence check confirms that the components partition K16.

The certificate fixes one bit by global complement. It excludes every induced C5 and the two designated nets, on either side of the proposed discordance. Then it checks transitive orientations of both the proposed discordance and its complement. An induced path of two edges forces them both to enter or both to leave the middle point. Once these signed equations are propagated, each graph triangle forbids its two cyclic orientations. These conditions are equivalent to transitivity, by inspecting the endpoints of every directed two-edge path. No assignment survives. The run visits 30,049 nodes and sends 12,674 full assignments to the orientation test.

## Standalone replay

The orientation and motif routines follow [Gauss's 18-label checker](https://github.com/eliottcassidy2000/math/commit/34d3ce51fe8660c2880ca096622eae54b2e30dfe) and [Kaczynski's 17-label follow-up](https://github.com/eliottcassidy2000/math/commit/6769409a172d4ed0930b11d942ca83cebecda3a3). The two-label puncture and literal repartition are new.

```js

const n=16,P=[[0,6,5,17,13],[1,7,2,16,8],[2,8,3,10,11],[2,3,16,5,12],[5,8,12,17,9],[8,10,9,13,15],[1,9,12,16,11],[1,12,3,15,17],[1,10,4,6,16]];
const E=[],ind=Array.from({length:n},()=>Array(n).fill(-1));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ind[i][j]=ind[j][i]=E.length;E.push([i,j]);}
function solve(groups){
const owner=E.map(()=>-1);
for(let j=0;j<groups.length;j++)for(const [a,b] of groups[j]){
 const z=ind[a][b];if(owner[z]>=0)throw Error("edge overlap");owner[z]=j;
}
if(owner.includes(-1)||groups.length!==23)throw Error("bad partition");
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
const all=(1<<23)-1;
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
const idx=clauses.map((_,i)=>i),weights=Array.from({length:23},(_,i)=>3**(-i/6));
function search(t0,f0,active){
 if(S.length)return;nodes++;let t=t0,f=f0;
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
 const sc=new Float64Array(23);for(const i of active){
  let w=(A[i]|B[i])&free,z=0,u=w;
  while(u){u&=u-1;z++;}
  const wgt=2**(-z);
  while(w){const q=w&-w;w^=q;sc[31-Math.clz32(q)]+=wgt;}
 }
 let i=-1;for(let j=0;j<23;j++)if(free>>j&1&&(i<0||sc[j]>sc[i]))i=j;
 search(t|1<<i,f,active);search(t,f|1<<i,active);
}

search(0,1,idx);return {S,nodes,leaves};}


const groups=[
 [[0,1],[1,2],[0,2],[0,3],[1,4],[2,5]],
 [[10,11],[11,12],[10,12],[10,13],[11,14],[12,15]],
 [[2,7],[2,9],[4,7],[4,10],[6,7],[6,8],[6,15],[10,15]],
 [[0,7],[5,7],[3,5],[3,10],[0,10]],
 [[7,13],[13,0],[0,4],[4,15],[15,7]],
 [[1,15],[9,15],[7,9],[7,10],[1,10]],
 [[2,3],[3,14],[14,5],[5,10],[10,2]],
 [[12,14],[14,13],[13,1],[1,3],[3,12]],
 [[6,13],[8,13],[8,9],[9,10],[6,10]],
 [[1,6],[6,11],[9,11],[5,9],[1,5]],
 [[0,6],[6,5],[5,15],[15,11],[11,0]],
 [[15,2],[2,6],[6,9],[9,3],[3,15]],
 [[12,2],[2,13],[13,4],[4,5],[5,12]],
 [[9,12],[12,0],[0,5],[5,13],[13,9]],
 [[0,8],[3,8],[3,13],[13,15],[0,15]],
 [[1,8],[8,10],[10,14],[14,9],[9,1]],
 [[2,4],[4,3],[3,7],[7,8],[8,2]],
 [[4,8],[8,11],[11,7],[7,12],[12,4]],
 [[1,7],[7,14],[14,2],[2,11],[11,1]],
 [[0,9],[9,4],[4,6],[6,14],[14,0]],
 [[1,12],[12,8],[8,15],[15,14],[14,1]],
 [[3,6],[6,12],[12,13],[13,11],[11,3]],
 [[4,11],[11,5],[5,8],[8,14],[14,4]]
];
const R=solve(groups);
if(R.S.length||R.nodes!==30049||R.leaves!==12674)throw Error(JSON.stringify(R));
console.log(R);

```
