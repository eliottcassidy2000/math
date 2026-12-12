# Nine eight-state blocks in the 225-edge plateau

On the [81-site twisted ternary board](./euler_erdos151_225_aperiodic_neighbours_and_local_shared_line_barrier_20261212.md), take the two-tag seed of covectors (4,37) and the comparison in its six-state shared-line registers. A first factorization of its 18 two-line exits produces nine disjoint groups of four planes with three optimal choices each. Reopen **every** shared line internal to each four-plane group, including the ninth group of line registers overlooked by the initial move support. Exactly 36 shared lines are now free; freeze the 72 lines between groups.

The restricted minimum is still **225**. Each group has **eight** optimal shared words, each with exactly one physical private completion. Thus this is an explicit family of **8^9 = 134,217,728 actual 225-edge palettes**, not just boundary words. Of these **134,215,704** have trivial translation stabilizer. The graph of minimum words, adjacent for exactly two changed shared lines within the family, is the Cartesian product of nine 8-cycles. It has degree 18, diameter 36, and distance enumerator (1+2t+2t²+2t³+t⁴)^9 about any one word.

This is a result about one frozen boundary, not the number of whole-board optima or a proof that no 222–224 palette exists.

## Local cycle and two exact weight enumerators

Every 4-plane group now contains four internal shared registers. It has 6^4=1,296 independent shared trials, and sums private completions on its four planes. For example the first local minimum cycle (as four-symbol words) is

    0040 → 0024 → 0422 → 4222 → 2242 → 2204 → 2400 → 4000 → 0040.

Adjacent words differ in two slots and no other pair does. There are two minima for each of the four choices of doubled register. The original three choices on this block hold its third register fixed; their induced graph is a two-edge path in the octagon. Different blocks touch disjoint plane sets, so there is no residual private gluing. In each group the polynomial counting shared words at their minimum completion cost has coefficient list from degree zero:

    [0, 8, 48, 112, 169, 204, 186, 196, 176, 108, 64, 24, 1, 0, 0, 0, 0].

The polynomial Q counting **all physical completions**, not just cheapest replies, has coefficient list

    [0, 8, 240, 3224, 25625, 134320, 491036, 1291048, 2477727, 3478588, 3537654, 2545344, 1242572, 383856, 66554, 5084, 81].

Both polynomials mark local excess over one red per pure line. Thus the physical enumerator is z^216 Q(z)^9. It gives **36,238,786,560 physical palettes of 226 reds** in this family, none with nontrivial translation period. The replay constructs each coefficient from the actual private-double distribution, not a fit to low degrees.

## Exact period sieve at every weight

The only translations that can preserve any word in this frozen family are H={0,14,25,32,43,45,61,63,77}. Each outside translation already disagrees on two frozen shared-line states after transporting the actual minority edge. H preserves the frozen pattern and acts regularly on the nine groups. No special assumption about a choice within a group is needed: a nonidentity translation moves through a full three-cycle of groups, preserving local cost and returning by the identity after three hops. Thus the physical enumerator fixed by one given nonidentity translation is z^216 Q(z³)^3. The enumerator fixed by all of H is z^216 Q(z^9). The nontrivially periodic enumerator is exactly

    z^216 (4 Q(z³)^3 − 3 Q(z^9)),

because the four subgroups of order three have pairwise intersection equal to the global fixed set. The coefficient at 225 is 4·8³−3·8=2024, leaving the announced 134,215,704 aperiodic optima.

## Crossing the enlarged boundary

Allow exactly one or two of the 72 inter-group lines to depart from their frozen word, while all 36 internal registers and all private colors are reoptimized. The minimum for either outer shell is **226**. At one changed line, 144 of the 360 exterior assignments attain this minimum. At two changed lines, 72 of the 63,900 assignments attain it. Thus these really are walls of this product of octagons: reaching another cost-225 family, or improving cost from this boundary, needs at least three simultaneous exterior changes. This does not preclude a path that passes through a higher physical cost.

## Replay

The code starts with a direct construction of the actual physical lines and the nine-register plane table. It checks the two polynomials, every local octagon, the translation action, and both exterior shells. The inner plane table is the same as in the earlier [boundary calculation](./euler_erdos151_225_aperiodic_neighbours_and_local_shared_line_barrier_20261212.md). Here each entry also retains the full private-weight count.
```js


function model(r,S){
 const n=3**r,V=Array.from({length:n},(_,i)=>Array.from({length:r},(_,j)=>Math.floor(i/3**j)%3));
 const id=u=>u.reduce((s,v,j)=>s+v*3**j,0),A=V.map(v=>V.map(w=>id(v.map((x,j)=>(x+w[j])%3)))),N=V.map(v=>id(v.map(x=>(3-x)%3))),edge=Array.from({length:n},()=>new Int16Array(n).fill(-1)),EL=new Int16Array(n*S.length),EP=new Uint8Array(n*S.length),L=[],T=[];
 for(let i=0;i<S.length;i++)for(let x=0;x<n;x++)edge[x][A[x][S[i]]]=edge[A[x][S[i]]][x]=n*i+x;
 EL.fill(-1);
 for(let i=0;i<S.length;i++)for(let x=0;x<n;x++)if(EL[i*n+x]<0){const e=[x,A[x][S[i]],A[x][N[S[i]]]].sort((a,b)=>a-b).map(x=>i*n+x);
 e.forEach((x,j)=>{EL[x]=L.length;EP[x]=j;});L.push(e);}
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if(edge[x][y]>=0)for(let z=y+1;z<n;z++)if(edge[x][z]>=0&&edge[y][z]>=0)T.push([edge[x][y],edge[x][z],edge[y][z]]);
 return {n,S,A,N,V,edge,EL,EP,L,T};
}
function tables(H){
 const l=H.L.map(t=>t.map(x=>1<<x)),T=H.T.map(t=>t.reduce((s,x)=>s|1<<x,0)),rows=Array.from({length:512},()=>[]);
 function go(i,b,c,w){
  if(i===9){for(const a of T){const v=c&a;if(!v||v===a)return;}rows[b].push(w);return;}
  const d=l[i][0]|l[i][1]|l[i][2];for(let j=0;j<3;j++){
   go(i+1,b,c|l[i][j],w|(j<<(2*i)));
   go(i+1,b|1<<i,c|(d^l[i][j]),w|(j<<(2*i)));
  }
 }
 go(0,0,0,0);return rows;
}


function localSearch(G,H,TAB,ds){
 const {A,N,V,S,n,edge,EL,EP,L}=G,P0=[];
 for(const[a,b] of [[1,3],[1,9],[3,27],[10,27]]){
  const seen=new Int8Array(n);for(let x=0;x<n;x++)if(!seen[x]){
   const X=[];for(const y of [0,b,N[b]])for(const z of [0,a,N[a]])X.push(A[x][A[y][z]]);
   X.forEach(v=>{seen[v]=1});
   const e=H.L.map(t=>t.map(q=>{const z=q%9,w=H.A[z][H.S[q/9|0]];return edge[X[z]][X[w]];}));
   P0.push({l:e.map(t=>EL[t[0]]),p:e.map(t=>t.map(z=>EP[z]))});
  }
 }
 const inc=Array.from({length:216},()=>[]);P0.forEach(({l},i)=>l.forEach(x=>inc[x].push(i)));
 const shared=inc.flatMap((a,i)=>a.length===2?[i]:[]),I=new Int16Array(216).fill(-1);shared.forEach((s,i)=>I[s]=i);
 const size=6**6,pow=Array.from({length:6},(_,i)=>6**i),tables=new Map();
 function table(mask){
  if(tables.has(mask))return tables.get(mask);
  const cost=new Int8Array(size).fill(127),word=new Int32Array(size).fill(-1),counts=Array.from({length:4},()=>new Uint16Array(size));
  for(let b=0;b<512;b++){
   let c=0;for(let j=0;j<9;j++)if(b>>j&1&&!(mask>>j&1))c++;
   for(const r of TAB[b]){
    let k=0,s=0;
    for(let j=0;j<9;j++)if(mask>>j&1)k+=pow[s++]*((r>>(2*j)&3)+3*(b>>j&1));
    counts[c][k]++;if(c<cost[k]){cost[k]=c;word[k]=r|(b<<18);}
   }
  }
  tables.set(mask,{cost,word,counts});return{cost,word,counts};
 }
 const uses=shared.map(x=>[]),P=P0.map(({l,p},f)=>{
  const face=[],mp=0;let mask=0;
  for(let j=0;j<9;j++)if(I[l[j]]>=0){
   let b=pow[face.length],k=I[l[j]],d=Array.from({length:6},(_,z)=>b*(p[j].indexOf(z%3)+3*(z/3|0)));
   face.push({k,j,d});uses[k].push({f,d});mask|=1<<j;
  }
  return {l,p,face,...table(mask)};
 });

return {P,shared,uses};}
const G=model(4,[1,3,4,9,10,27,30,37]),H=model(2,[1,3,4]),{P,shared,uses}=localSearch(G,H,tables(H));
const X=[..."020221011221011020011020221411225030225030411030411225202001211112022010100121220202100112121022001010211220"].map(Number),B=[[[0,27,54,81],[0,9,18,27]],[[4,32,58,95],[1,10,23,31]],[[8,34,62,106],[2,11,25,35]],[[10,38,68,86],[3,13,20,32]],[[14,40,69,97],[4,14,22,33]],[[15,42,64,99],[5,12,24,28]],[[20,46,79,88],[6,17,19,34]],[[21,48,74,90],[7,15,21,29]],[[25,53,75,104],[8,16,26,30]]];

function mult(a,b){const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
const out=[];
for(const [L,F] of B){
 for(const g of L)if(!uses[g].every(u=>F.includes(u.f)))throw Error('bad support');
 let min=Array(17).fill(0),all=Array(17).fill(0),opt={};
 for(let q=0;q<6**L.length;q++){
  const Y=X.slice(),sym=L.map((k,i)=>Y[k]=(q/(6**i)|0)%6);
  let off=sym.filter(x=>x>=3).length, co=[1],t=off;
  for(const i of F){const p=P[i], k=p.face.reduce((s,{k,d})=>s+d[Y[k]],0);co=mult(co,p.counts.map(a=>a[k]));t+=p.cost[k];}
  min[t]++;for(let j=0;j<co.length;j++)all[off+j]+=co[j];if(t===1)opt[sym.join("")]=co[1-off];
 }
 out.push({min,all,opt});
}
const edit=new Set(B.flatMap(x=>x[0])),BID=new Map(B.flatMap(([L],i)=>L.map(x=>[x,i])));
if(edit.size!==36||new Set(B.flatMap(x=>x[1])).size!==36||X.some((v,i)=>!edit.has(i)&&v>=3))throw Error("factor coverage");
const I=new Map(shared.map((s,i)=>[s,i])),H0=[];
for(let t=0;t<81;t++){
 const maps=shared.map(u=>{const ed=G.L[u].map(e=>81*(e/81|0)+G.A[e%81][t]);return [I.get(G.EL[ed[0]]),ed.map(e=>G.EP[e])];});
 const admissible=maps.every(([j,p],i)=>edit.has(i)||edit.has(j)||X[j]===p[X[i]%3]+3*(X[i]/3|0));
 if(admissible){
  if(!maps.every(([j,p],i)=>edit.has(i)===edit.has(j)))throw Error('not invariant');
  const R=B.map(([L])=>[...new Set(L.map(i=>BID.get(maps[i][0])))]);if(R.some(x=>x.length!==1||x[0]===undefined))throw Error('not blocks');
  H0.push([t,R.flat()]);
 }
}
if(H0.length!==9||new Set(H0.map(v=>v[1][0])).size!==9)throw Error("group");


for(const {min,all,opt} of out){
 if(min.join()!=="0,8,48,112,169,204,186,196,176,108,64,24,1,0,0,0,0"||all.join()!=="0,8,240,3224,25625,134320,491036,1291048,2477727,3478588,3537654,2545344,1242572,383856,66554,5084,81")throw Error('block polynomial');
 const W=Object.keys(opt),D=W.map(x=>W.flatMap((y,j)=>[...x].filter((c,k)=>c!==y[k]).length===2?[j]:[])),reach=new Set([0]);
 for(let k=0;k<8;k++)for(const q of reach)D[q].forEach(v=>reach.add(v));
 if(W.length!==8||Object.values(opt).some(x=>x!==1)||reach.size!==8||D.some(a=>a.length!==2))throw Error('local cycle');
}


const fB=new Map(B.flatMap(([L,F],i)=>F.map(f=>[f,i]))),freeze=X.flatMap((_,i)=>edit.has(i)?[]:[i]),touch=freeze.map(k=>[...new Set(uses[k].map(u=>fB.get(u.f)))]);
const memo=B.map(()=>new Map()),codes=B.map(([L,F])=>Array.from({length:6**L.length},(_,q)=>{
 const Y=X.slice(),sym=L.map((k,i)=>Y[k]=(q/(6**i)|0)%6);
 return [sym.filter(x=>x>=3).length,F.map(f=>P[f].face.reduce((s,{k,d})=>s+d[Y[k]],0))];
}));
function best(i,ed){
 const key=ed.flat().join(",");let v=memo[i].get(key);if(v)return v;
 const F=B[i][1],delta=F.map(f=>ed.reduce((s,[k,c])=>{const u=uses[k].find(u=>u.f===f);return s+(u?u.d[c]-u.d[X[k]]:0)},0));
 let min=127,which=[];
 for(const [q,[base,code]] of codes[i].entries()){
  let c=base;for(let j=0;j<F.length;j++)c+=P[F[j]].cost[code[j]+delta[j]];
  if(c<min){min=c;which=[];}if(c===min)which.push(q);
 }
 v=[min,which];memo[i].set(key,v);return v;
}
let hist=[{},{}],wins=[],min=9, rmin=[Infinity,Infinity];
function test(A){
 let ed=A.map(([j,c])=>[freeze[j],c]),changes=[...new Set(A.flatMap(([j])=>touch[j]))],q=9-changes.length+ed.filter(([k,c])=>c>=3).length;
 let mul=8**(9-changes.length);
 for(const u of changes){const [v,w]=best(u,ed.filter(([k])=>uses[k].some(a=>fB.get(a.f)===u)));q+=v;mul*=w.length;}
 let t=A.length-1;hist[t][q]=(hist[t][q]??0)+1;rmin[t]=Math.min(rmin[t],q);
 if(q<=9)wins.push({ed,q,mul,touched:changes});if(q<min)min=q;
}
for(let i=0;i<freeze.length;i++)for(let c=0;c<6;c++)if(c!==X[freeze[i]]){
 test([[i,c]]);
 for(let j=i+1;j<freeze.length;j++)for(let d=0;d<6;d++)if(d!==X[freeze[j]])test([[i,c],[j,d]]);
}
if(wins.length||rmin.join()!=='10,10'||hist[0][10]!==144||hist[1][10]!==72)throw Error('outer boundary');

```
