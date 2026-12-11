# Two winding squares: parity, census, and growth on the four-tick wire board

Continue the [444-state winding-free seam transfer](https://github.com/eliottcassidy2000/math/commit/679dda4cb8a062b532b4cdb0b5d5952cc1d85437), now retaining exactly two winding faces on the **unsheared** four-tick board. Let A_w count labeled oriented quadrangulations with exactly two winding squares, for w≥5. The complete results are:

- A_w=0 at every even width. At odd widths it begins 12,300; 148,288; 1,786,248; 20,774,776 at w=5,7,9,11.
- At odd widths A_w is asymptotic to c·w·λ^w for a positive constant c, where λ=sqrt((11+sqrt(65))/2). In particular the exponential rate is the same as for winding-free rotations at even widths; letting in the minimal two-face defect costs no entropy per column.
- A weighted finite transfer and a rational generating function give the exact integer count at any width. The count is also the count of minimum-genus deck-invariant lifts on odd widths with time-wrap order r>1, when rotations are labeled on the fixed cover. The no-shear hypothesis is material: compare [Shannon's exact sheared counts](https://github.com/eliottcassidy2000/math/commit/f8b408dca909477972e6a7331f40da35f487d679).

## Add winding as a formal variable

At width at least five every quadrangular face has horizontal lift displacement zero. Its temporal displacement is 0, +4 or −4. Exactly two nonzero faces must be one of each sign, by total oriented displacement zero. Add those faces to the strip dictionary. There are now 86 square templates and 186 possible faces visiting the central column. Retain at most one face of each nonzero sign in any panel. This keeps all candidate rotations with exactly two winding faces, including those where the two never visit the same column. Give an edge the weight z^i for i winding faces anchored at the column being processed. A span-two face is still charged just once, at its leftmost column. A span-zero face can be chosen inside a panel; the transfer counts any parallel panel choices with their multiplicities.

The seam gluing proof is the same as for the earlier unweighted graph. If M(z)=T+zU+z²V, the count is [z²]tr(M(z)^w). The live graph before the global count trim has 2,532 states with 10,898 edges, split 5,290/3,748/1,860 by weight degree. The 40,064-node search includes partial panels; no stopping limit is reached.

A contributing walk contains one V edge or two U edges, separated by T-walks. To trim: keep the V edges with a T return; for two U edges a→b and c→d retain the pair iff b reaches c and d reaches a via T. Keep precisely the union of the corresponding return corridors. There are 696 usable V edges, 868 usable U edges occurring in 3,498 unordered pairs, and 904 retained states. No U edge admits a single T return. In the double-width parity expansion of the zero graph, every V edge fails the odd-length T return, and every usable U pair fails to have the same parity on its two return pieces. These are exactly the two ways to have even total length, so the finite replay proves the even-width vanishing.

## Rational count and the asymptotic

Put R=(1−xT)^(-1) using the trimmed matrices. Marking one winding edge (or one of the two single-winding edges) gives

    sum_(w≥1) ([z²]tr(M(z)^w)/w) x^w
      = x tr(VR) + (x²/2) tr(URUR).

For w≥5 the coefficients on the left are A_w/w. This is a rational function with a small sparse input certificate; no fit from initial width values is used.

Every zero-degree cyclic component is one of those of the winding-free seam transfer: on a cycle that charges no winding square none can occur in any seam state. In the trimmed graph all 23 original cyclic components remain. The unique largest component has period two and spectral radius λ; its two eigenvalues of modulus λ are simple, from the previous characteristic factors. Every other eigenvalue has modulus at most sqrt(5). A T route visits that largest component in no more than one contiguous stretch. In the term with two U edges, both zero stretches cannot visit it, because by strong connectivity that would give a T return around one U edge, which the replay excludes. Thus the rational function has at most simple poles at ±1/λ, not double poles. Every other nonzero pole has modulus at least 1/sqrt(5).

The replay finds a five-step closed walk of weight degree two through the largest zero-degree component, with one V edge. Inserting any even zero return at its marked start gives odd-width examples. The return count is bounded below by a positive constant times λ^(w−5), by irreducibility and period two. Cyclically moving the unique V edge to any of w positions gives distinct labeled walks; with its position given, the inserted return can be recovered from the fixed marked scaffold. Hence the leading odd coefficient is positive. Partial fractions (or the elementary rational coefficient recurrence) give A_w/w=c λ^w+O(ρ^w) along odd widths for every fixed sqrt(5)<ρ<λ. The finitely many lengths less than five in the formal graph cause no issue.

## Exact replay

The replay constructs the weighted transition graph, trims all walks of weight degree two exactly, proves parity by directed reachability, checks the five-step positive witness, and computes the counts through width 17.

```js
function solveW(limit=10000000){
const X=[0,1,-1,0,-1,1],Y=[1,1,1,-1,-1,-1],m=x=>(x%4+4)%4;let fs=[],seen=new Set();
for(let t=0;t<4;t++)for(let a=0;a<6;a++)for(let b=0;b<6;b++)for(let c=0;c<6;c++)for(let d=0;d<6;d++){
 let p=[a,b,c,d],x=0,y=t,pts=[];for(let j=0;j<4;j++){pts.push([x,y,p[j]]);x+=X[p[j]];y=m(y+Y[p[j]])}
 if(x||y!==t||new Set(pts.map(v=>v[0]*4+v[1])).size!==4)continue;
 let lo=Math.min(...pts.map(z=>z[0]));pts.forEach(z=>z[0]-=lo);
 let key=pts.map((_,i)=>pts.slice(i).concat(pts.slice(0,i)).join()).sort()[0];if(seen.has(key))continue;seen.add(key);fs.push({pts,wind:p.reduce((s,z)=>s+Y[z],0)/4})
}
const row=Array.from({length:24},()=>[]),occ=new Uint8Array(20),R=new Int8Array(120).fill(-1);
const A=[],want=(1<<24)-1;
for(let i=0;i<fs.length;i++){
 const {pts:face,wind}=fs[i],span=Math.max(...face.map(p=>p[0]));
 for(let b=-span;b<=0;b++){
  let f=[],m0=0,left=b<0?i*2+(-1-b):-1,right=b+span>0?i*2+(-b):-1;
  for(let j=0;j<4;j++){let [x,t,d]=face[j],nd=face[(j+1)%4][2],u=d;
   let ox=x+b,v=(ox+2)*4+t,w=(ox+X[d]+2)*4+m(t+Y[d]);
   f.push([v,u,6*w+(d+3)%6,nd]);
   if(!ox)m0|=1<<(6*t+d);
  }
  const z={f,m0,left,right,wind:b===0?Math.abs(wind):0,type:wind===0?0:wind===1?1:2};A.push(z);for(let k=0;k<24;k++)if((m0>>k)&1)row[k].push(z)
 }
}
const BC=[],BL=[],BR=[],map=new Map(),adj=[];let nodes=0,num=0,abort=false;
function id(a){let k=a.slice().sort((x,y)=>x-y).join();let i=map.get(k);if(i!==undefined)return i;i=adj.length;map.set(k,i);adj.push(new Map());return i;}
function test(z,apply){
 let j=0;for(;j<4;j++){
  const [v,u,s,t]=z.f[j];
  if((occ[v]>>u)&1)break;
  let k=t,c=1, po=s-s%6;
  while(k!==s%6&&R[po+k]!==-1){k=R[po+k];c++}
  if(k===s%6&&c!==6)break;
  occ[v]|=1<<u;R[s]=t;
 }
 if(!apply||j!==4){for(let k=0;k<j;k++){const [v,u,s]=z.f[k];occ[v]^=1<<u;R[s]=-1}}
 return j===4;
}
function undo(z){for(const [v,u,s] of z.f){occ[v]^=1<<u;R[s]=-1}}
function rec(mask, W, signs){
 if(++nodes>limit){abort=true;return}
 if(mask===want){let a=id(BL),b=id(BR);const u=adj[a].get(b)??[];u[W]=(u[W]??0)+1;adj[a].set(b,u);num++;return}
 let bs=null;
 for(let j=0;j<24;j++)if(!((mask>>j)&1)){
  let z=row[j].filter(a=>!(mask&a.m0)&&!(signs&a.type)&&test(a,false));if(!z.length)return;
  if(bs===null||z.length<bs.length){bs=z;if(z.length===1)break}
 }
 for(const a of bs){if(!test(a,true))throw Error("apply");if(a.left>=0)BL.push(a.left);if(a.right>=0)BR.push(a.right);
  rec(mask|a.m0,W+a.wind,signs|a.type);
  if(a.left>=0)BL.pop();if(a.right>=0)BR.pop();undo(a);
  if(abort)return;
 }
}
rec(0,0,0);
let edges=adj.reduce((s,a)=>s+a.size,0);return {dict:fs.length,rows:A.length,nodes,num,abort,states:adj.length,edges,adj:adj.map(a=>[...a]),keys:[...map.keys()]};
}
function trim(G){
 const n=G.adj.length,edges=Array.from({length:3},()=>[]),Z=Array.from({length:n},()=>[]),ZI=Array.from({length:n},()=>[]);
 G.adj.forEach((row,v)=>row.forEach(([w,p])=>p.forEach((k,d)=>{if(k){edges[d].push([v,w,k]);if(!d){Z[v].push(w);ZI[w].push(v);}}})));
 function reach(v,A){let q=[v],a=new Uint8Array(n);a[v]=1;for(let s of q)for(let w of A[s])if(!a[w]){a[w]=1;q.push(w);}return a}
 const ways=Z.map((_,v)=>reach(v,Z)), back=Z.map((_,v)=>reach(v,ZI));
 const E2=edges[2].filter(([a,b])=>ways[b][a]);
 const E1=edges[1].filter(([a,b])=>!ways[b][a]);
 if(E1.length!==edges[1].length)throw Error("odd winding");
 let pairs=0;const use=new Uint8Array(n), f1=new Uint8Array(E1.length);
 for(const [a,b] of E2)for(let j=0;j<n;j++)if(ways[b][j]&&back[a][j])use[j]=1;
 for(let i=0;i<E1.length;i++)for(let j=i+1;j<E1.length;j++){
  const [a,b]=E1[i],[c,d]=E1[j];if(!ways[b][c]||!ways[d][a])continue;
  f1[i]=f1[j]=1;pairs++;
  for(let v=0;v<n;v++)if(ways[b][v]&&back[c][v]||ways[d][v]&&back[a][v])use[v]=1
 }
 const vertices=[...Array(n).keys()].filter(i=>use[i]);const map=new Map(vertices.map((v,i)=>[v,i]));
 function renum(e){return e.filter(([a,b])=>map.has(a)&&map.has(b)).map(([a,b,w])=>[map.get(a),map.get(b),w]);}
 return {n,edgeCounts:edges.map(x=>x.length),E2:E2.length,E1:f1.reduce((a,b)=>a+b,0),pairs,m:vertices.length,edges:[renum(edges[0]),renum(E1.filter((_,i)=>f1[i])),renum(E2)]};
}
function scc(z){
 const n=z.m,A=Array.from({length:n},()=>[]),R=A.map(()=>[]),E=z.edges[0];
 for(const [a,b] of E){A[a].push(b);R[b].push(a)}
 function reachable(v,G){let s=[v],S=new Set(s);for(const u of s)for(const w of G[u])if(!S.has(w)){S.add(w);s.push(w)}return S}
 const C=[],id=new Int32Array(n).fill(-1);
 for(let v=0;v<n;v++)if(id[v]<0){let x=reachable(v,A),y=reachable(v,R);let s=[...x].filter(w=>y.has(w));for(let w of s)id[w]=C.length;C.push(s)}
 const big=C.find(x=>x.length===124);
 return {A,R,C,id,big};
}
function seed(z,S){
 let n=z.m, A=Array.from({length:n},()=>[]);z.edges.forEach((l,g)=>{for(const [a,b,w] of l)A[a].push([b,g]);});
 for(let v of S.big){
  let prev=new Int32Array(6*n).fill(-2),D=[v];prev[v]=-1;
  for(let u of D){let p=(Math.floor(u/n))%2,g=Math.floor(u/(2*n));
   for(const [q,c] of A[u%n]){if(c+g>2)continue;
    const dst=((c+g)*2+1-p)*n+q;if(prev[dst]!==-2)continue;prev[dst]=u;D.push(dst)
   }
  }
  let y=5*n+v;if(prev[y]===-2)continue;let P=[];while(y!==-1){P.push([y%n,Math.floor(y/(2*n))]);y=prev[y];}return P.reverse();
 }
}
function checkParity(z){
 const n=z.m, A=Array.from({length:n},()=>[]);for(const [a,b] of z.edges[0])A[a].push(b);
 const R=A.map((_,v)=>{const a=new Uint8Array(2*n),q=[v];a[v]=1;for(const j of q)for(const w of A[j%n]){const k=(j<n?n:0)+w;if(!a[k]){a[k]=1;q.push(k)}}return a});
 let e2=0, e1=0;
 for(const [a,b] of z.edges[2]) e2+=R[b][n+a];
 const B=z.edges[1];for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){const [a,b]=B[i],[c,d]=B[j];if((R[b][c]&&R[d][a])||(R[b][n+c]&&R[d][n+a]))e1++;}
 return {evenE2:e2,evenE1Pairs:e1};
}
function counts(z,W=17){
const n=z.m,A=Array.from({length:n},()=>[]),res=Array(W+1).fill(0n);
z.edges.forEach((l,d)=>{for(const [a,b,w] of l)A[a].push([b,d,BigInt(w)])});
for(let x=0;x<n;x++){
 let v=[new Map([[x,1n]]),new Map(),new Map()];
 for(let j=1;j<=W;j++){
  const b=[new Map(),new Map(),new Map()];
  for(let g=0;g<3;g++)for(const [a,h] of v[g])for(const [y,d,w] of A[a])if(g+d<=2)b[g+d].set(y,(b[g+d].get(y)??0n)+h*w);
  res[j]+=b[2].get(x)??0n;v=b;
 }
}
return res.map(String)
}
const g=solveW(),z=trim(g),s=scc(z);
const check=(c)=>{if(!c)throw Error("certificate changed")};
check(!g.abort&&g.dict===86&&g.rows===186&&g.nodes===40064&&g.num===10898&&g.states===2532&&g.edges===10898);
check(z.m===904&&z.E1===868&&z.E2===696&&z.pairs===3498);
const parity=checkParity(z),witness=seed(z,s),read=counts(z);
check(parity.evenE2===0&&parity.evenE1Pairs===0&&witness.length===6&&witness[0][0]===witness[5][0]&&witness[5][1]===2);
check(read[5]==="12300"&&read[7]==="148288"&&read[9]==="1786248"&&read[17]==="27844729080");
console.log(parity,witness,read);
```
