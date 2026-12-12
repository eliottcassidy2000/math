# The first parity-equality design at 18 labels needs two relays in this chart

[Kaczynski's equality analysis](https://github.com/eliottcassidy2000/math/commit/972d0eebad179db1481605cda7c587bd39769d52) shows that the unrounded odd-degree bound can be tight only with pentagons and disjoint spanning nets. The first eligible positive order is 18. Here is an explicit equality **edge partition**: three disjoint nets and 27 pentagons partition K18. But this particular order promise does not turn that partition into a 123-read reconstruction. It has three disjoint collision supports and needs **exactly two** extra relays. This gives the unrestricted bracket **123–125** at 18 labels, not proof that the unrestricted answer is 125.

## The cyclic partition and the missing information

Partition labels into three successive blocks of six. In each block take the net with triangle 0,1,2 and pendants 03,14,25, shifted by the block offset. Translate these nine base pentagons by +6 and +12 modulo 18:

    (0,6,5,17,13)    (1,7,2,16,8)    (2,8,3,10,11)
    (2,3,16,5,12)    (5,8,12,17,9)   (8,10,9,13,15)
    (1,9,12,16,11)   (1,12,3,15,17)  (1,10,4,6,16)

Number groups starting at zero: the three nets first, then each base pentagon with its two translates. Read a spanning tree in the comparison line graph within each component. This costs 153−30=123 and attains the raw component bound. However the following two orders agree on every such report:

    16 17 14 15 12 13 10 11  6  8  5  0  9  7  4  3  1  2
    16 17 14 15 12 13 10 11  6  8  3  7  2  5  9  1  0  4

Their discordance is exactly groups {0,20,25}. Translating the two orders gives the supports {1,18,26} and {2,19,24}. These three supports are disjoint. A rooted quartet tests a comparison in one group against a comparison in another, so a single added report can distinguish at most two of these three supports. Thus no one-relay repair of this partition works.

Two physical relays suffice: tie groups 0 and 3, and groups 2 and 18. In each case the corresponding graphs share a label, so a pair of incident comparisons exists and gives a literal rooted signed quartet. This does not change the baseline partition or require larger signed minors.

## Exact exclusion with the two relays

A putative difference is an assignment of one bit per comparison group. Root reversal lets us set bit 0 to zero; the first relay also sets bit 3 to zero, and the second equates bits 2 and 18. Exclude the constant zero assignment. The checker first excludes every induced pentagon and the three designated nets, allowing these to appear on either side of complementation. Each forbidden graph yields a clause: the cycle (or net) edge groups cannot all flip while the chord groups do not. A pattern with a group on both sides cannot occur, and is skipped.

For each surviving assignment, test both the proposed discordance graph and its complement for a transitive orientation. An induced two-edge path forces both edges into or both out of the center. Propagate those signed equations on edge orientations. If they do not contradict, keep one polarity variable per resulting constraint class; each graph triangle then rules out its two cyclic orientations. A direction satisfying these constraints is exactly transitive: any two-edge directed path either has its endpoints nonadjacent (ruled out by the path equations) or is part of a triangle whose long edge is forced by acyclicity. A permutation graph must pass both tests. The replay considers 29,448 assignments not excluded immediately by a forbidden induced pattern, and not one passes. This proves the two-relay bank; the explicit translated collisions separately show it is optimal **for this partition**.

```js
const n=18,P=[[0,6,5,17,13],[1,7,2,16,8],[2,8,3,10,11],[2,3,16,5,12],[5,8,12,17,9],[8,10,9,13,15],[1,9,12,16,11],[1,12,3,15,17],[1,10,4,6,16]];
const E=[],ind=Array.from({length:n},()=>Array(n).fill(-1));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ind[i][j]=ind[j][i]=E.length;E.push([i,j]);}
const net=k=>[[0,1],[1,2],[0,2],[0,3],[1,4],[2,5]].map(([i,j])=>[i+6*k,j+6*k]);
const cycle=a=>a.map((v,i)=>[v,a[(i+1)%a.length]]);
const groups=[...Array.from({length:3},(_,k)=>net(k)),...P.flatMap(a=>[0,6,12].map(s=>cycle(a.map(v=>(v+s)%18))))];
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

clauses.push([1<<2,1<<18],[1<<18,1<<2]);
const S=[];let nodes=0,leaves=0;
const A=new Int32Array(clauses.map(z=>z[0])),B=new Int32Array(clauses.map(z=>z[1]));
const idx=clauses.map((_,i)=>i),weights=Array.from({length:30},(_,i)=>3**(-i/6));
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
 const sc=new Float64Array(30);for(const i of active){
  let w=(A[i]|B[i])&free,z=0,u=w;
  while(u){u&=u-1;z++;}
  const wgt=2**(-z);
  while(w){const q=w&-w;w^=q;sc[31-Math.clz32(q)]+=wgt;}
 }
 let i=-1;for(let j=0;j<30;j++)if(free>>j&1&&(i<0||sc[j]>sc[i]))i=j;
 search(t|1<<i,f,active);search(t,f|1<<i,active);
}
search(0,9,idx); if(S.length)throw Error('relayed collision');

// Explicit collision for the bare partition, with its two cyclic translates.
const U=[16,17,14,15,12,13,10,11,6,8,5,0,9,7,4,3,1,2];
const W=[16,17,14,15,12,13,10,11,6,8,3,7,2,5,9,1,0,4];
let used=0;
for(const s of [0,6,12]){
 const a=U.map(v=>(v+s)%18),b=W.map(v=>(v+s)%18);
 const hit=new Map();
 for(let i=0;i<E.length;i++){
  const [u,v]=E[i],p=+( (a.indexOf(u)<a.indexOf(v)) !== (b.indexOf(u)<b.indexOf(v)) );
  if(hit.has(owner[i])&&hit.get(owner[i])!==p)throw Error("not constant on component");
  hit.set(owner[i],p);
 }
 const m=[...hit].reduce((r,[j,v])=>r|(v<<j),0);
 if((m&used)||m.toString(2).replaceAll("0","").length!==3)throw Error("not disjoint");
 used|=m;
}
for(const [a,b] of [[0,3],[2,18]])if(!groups[a].flat().some(u=>groups[b].flat().includes(u)))throw Error("illegal relay");
console.log({nodes,leaves,unexcluded:S.length,reads:153-30+2});
```
