# Eighteen-label rooted quartet optimum: exactly 123

The lower bound is 123 by the parity-refined component count: at order 18 there are 153 comparisons, and the guard components in a successful bank number at most 30. The known equality partition with three nets and 27 pentagons needed two relays, but the relays are not intrinsic. Two disjoint three-pentagon trades remove all collisions while retaining the equality type.

## Trades

Use [Gauss's initial equality partition](https://github.com/eliottcassidy2000/math/blob/34d3ce51fe8660c2880ca096622eae54b2e30dfe/05-knowledge/results/gauss_tournament_quartet_eighteen_net_design_two_relays_20261212.md) with its zero-based group names. Keep the nets and replace just these groups, each list in cycle order:

    4: 6 15 9 11 12
    5: 0 7 5 3 12
    9: 1 6 13 11 5
    24: 0 9 3 15 17
    25: 1 17 11 7 12
    26: 2 11 10 3 8

The groups (5,24,25) trade amongst themselves, and separately (4,9,26) trade amongst themselves. The first trade breaks two of the three previously exhibited collision supports and the second breaks the remaining one. Neither support removal nor the edge partition alone proves success, since new collisions could appear.

Take a spanning tree of the line graph inside each group. Its edges are physical rooted quartets, since the corresponding comparisons share a label. The total is 3*5+27*4=123. A colliding pair of orders would have a discordance graph that is a proper nonempty union of the 30 groups. The replay below eliminates every such union. It fixes bit 0 to zero by global complement, prunes induced pentagons and designated nets, and then requires transitive orientations on both the resulting graph and its complement. It explores 252029 search nodes and tests 101387 complete assignments after motif pruning. No relays are in the replay.

## Standalone exact replay

The orientations and motif-check routines are adapted from Gauss's linked checker; the modified edge partition and the no-relay test are the new certificate.

```js
const n=18,P=[[0,6,5,17,13],[1,7,2,16,8],[2,8,3,10,11],[2,3,16,5,12],[5,8,12,17,9],[8,10,9,13,15],[1,9,12,16,11],[1,12,3,15,17],[1,10,4,6,16]];
const E=[],ind=Array.from({length:n},()=>Array(n).fill(-1));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ind[i][j]=ind[j][i]=E.length;E.push([i,j]);}
const net=k=>[[0,1],[1,2],[0,2],[0,3],[1,4],[2,5]].map(([i,j])=>[i+6*k,j+6*k]);
const cycle=a=>a.map((v,i)=>[v,a[(i+1)%a.length]]);
const groups=[...Array.from({length:3},(_,k)=>net(k)),...P.flatMap(a=>[0,6,12].map(s=>cycle(a.map(v=>(v+s)%18))))];

groups[5]=[[0,7],[5,7],[3,5],[3,12],[0,12]];
groups[24]=[[0,9],[3,9],[3,15],[15,17],[0,17]];
groups[25]=[[1,17],[11,17],[7,11],[7,12],[1,12]];
groups[4]=[[6,15],[9,15],[9,11],[11,12],[6,12]];
groups[9]=[[1,6],[6,13],[11,13],[5,11],[1,5]];
groups[26]=[[2,11],[10,11],[3,10],[3,8],[2,8]];
const result=(()=>{
const owner=E.map(()=>-1);
for(let j=0;j<groups.length;j++)for(const [a,b] of groups[j]){
 const z=ind[a][b];if(owner[z]>=0)throw Error("edge overlap");owner[z]=j;
}
if(owner.includes(-1)||groups.length!==30)throw Error("bad partition");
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
for(let k=0;k<3;k++){
 let other=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  const g=owner[ind[i+6*k][j+6*k]];if(g!==k)other|=1<<g;
 }
 clause(1<<k,other);
}
const clauses=[...table.values()].flatMap(([a,b])=>[[a,b],[b,a]]);
const all=(1<<30)-1;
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
const idx=clauses.map((_,i)=>i),weights=Array.from({length:30},(_,i)=>3**(-i/6));
function search(t0,f0,active){
 if(S.length)return; nodes++;let t=t0,f=f0;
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
 const sc=new Float64Array(30);for(const i of active){
  let w=(A[i]|B[i])&free,z=0,u=w;
  while(u){u&=u-1;z++;}
  const wgt=2**(-z);
  while(w){const q=w&-w;w^=q;sc[31-Math.clz32(q)]+=wgt;}
 }
 let i=-1;for(let j=0;j<30;j++)if(free>>j&1&&(i<0||sc[j]>sc[i]))i=j;
 search(t|1<<i,f,active);search(t,f|1<<i,active);
}
search(0,1,idx); return {nodes,leaves,S};


})();
if(result.S.length) throw Error("collision");
console.log({...result, reads:123});
```
