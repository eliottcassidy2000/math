# Unpinning both Mondrian boundaries still does not rescue the rival parity

For the 24-piece named plane contact graph, keep the normalized area 4435200 and the rival marked parity supports: odd widths {8,9,11,13}, odd normalized heights {1,2,3,20,23,24}. Both terminal *differences* are allowed to vary freely; only the zero reference potentials are fixed. I obtain exactly **441** allowable valuation words mod 512 and **one** word mod 1024, the same word as in the [pinned-boundary census](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md). The [free-boundary four-tile veto](https://github.com/eliottcassidy2000/math/blob/4b8bb5cdeea2bb5f77ee1c453adb80762b691397/research/mondrian-24-eleventh-bit-certificates-free-terminals.md) therefore exhausts the *entire rival parity class*: there is no realization mod 2048 even when changing the valuations and the two boundary sizes is allowed. This is about the named rival parity, not every parity placement that could occur with a different box.

## Only the incidence constraints are imposed on the boundaries

A valuation word v gives width and height valuations v_i and 8−v_i. Test each potential bit by the graph of equalities below its edge valuation and inequalities at the valuation. There is no extra edge joining or pinning the two boundary terminals. This gives independent affine binary systems on the two contact graphs; prune partial words whenever either system is inconsistent. Fix each left/bottom reference to 0 by translating its potentials.

At any consistent leaf construct reference potentials x,y with the required valuations. On an axis use a maximum spanning tree weighted by its valuations, **without a virtual boundary edge**. Each tree cut multiplied by 2 to the power of its edge valuation is a basis vector for changes maintaining divisibility. For a nontree edge the tree path has all weights at least as large as that edge's valuation. Thus these independent tree increments give all changes, and doubling them gives precisely the changes preserving the odd normalized units. In this version there are 13 width and 12 height coordinates, including the freely varying terminal increments.

Modulo 1024, the normalized area target is 1 mod 4, and the odd units have product 1 iff they agree mod 4. Their two lattice changes are even, so the resulting system is just binary elimination in 25 variables at each leaf. It leaves the single word asserted above. No actual width, actual height, positivity or real aspect ratio is imposed in that computation.

For completeness, the mod-2048 veto at that word does not then pin an outer dimension by hand. The odd-height edges 23,20,24 form a width path from the left terminal through 5376 and 7168 to the right, so the terminal width is automatically 0 mod 256. In the [signed four-tile contact-path proof](https://github.com/eliottcassidy2000/math/blob/7d4c572c92b344ac0ff3b53c8c89c38aa6b7c481/research/littlewood-mondrian-eleventh-bit-four-tile-contact-path-proof.md) that is all the width-boundary information needed, and the height-boundary value is not used. The signed sum is 4 mod 8 instead of 0.

## Exact replay

```js

const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);

const G=[V,H].map(E=>{const vs=vertices(E);return [E.map(a=>a.map(v=>vs.indexOf(v))),vs.length,vs];});
const mod=(x,m)=>(x%m+m)%m;
function seed(E,n,v){
 let X=Array(n).fill(0);
 for(let k=0;k<=8;k++){
  let adj=Array.from({length:n},()=>[]);for(let i=0;i<24;i++)if(v[i]>=k){const [a,b]=E[i],s=+(v[i]===k);adj[a].push([b,s]);adj[b].push([a,s]);}
  const cur=Array(n).fill(-1);
  for(let i=0;i<n;i++)if(cur[i]<0){cur[i]=0;let Q=[i];for(let j=0;j<Q.length;j++)for(const [b,s] of adj[Q[j]]){const x=cur[Q[j]]^s;if(cur[b]<0){cur[b]=x;Q.push(b);}else if(cur[b]!==x)return null;}}
  for(let i=0;i<n;i++)X[i]+=cur[i]<<k;
 }return X;
}
function tree(E,n,v){
 const p=Array.from({length:n},(_,i)=>i),root=x=>p[x]===x?x:(p[x]=root(p[x])),T=[];
 for(const j of v.map((_,i)=>i).sort((a,b)=>v[b]-v[a])){const [a,b]=E[j],i=root(a),w=root(b);if(i===w)continue;p[i]=w;T.push(j);}
 const cols=[];
 for(const j of T){
  const S=new Set([0]),Q=[0];for(let i=0;i<Q.length;i++)for(const z of T)if(z!==j){let a=E[z].indexOf(Q[i]);if(a<0)continue;const w=E[z][1-a];if(!S.has(w)){S.add(w);Q.push(w);}}
  cols.push(Array.from({length:n},(_,i)=>S.has(i)?0:2**v[j]));
 }return cols;
}
const W0=[8,9,11,13],H0=[1,2,3,20,23,24],v=Array.from({length:24},(_,i)=>W0.includes(i+1)?0:H0.includes(i+1)?8:-1);
let nodes=0,leaves=0, lifted=[];
const ok=()=>seed(...G[0].slice(0,2),v)&&seed(...G[1].slice(0,2),v.map(k=>k<0?-1:8-k));
function dfs(){
 nodes++;let best=[],idx=-1;
 for(let i=0;i<24;i++)if(v[i]<0){const options=[];for(let k=1;k<=7;k++){v[i]=k;if(ok())options.push(k);}v[i]=-1;
 if(!options.length)return null;if(idx<0||options.length<best.length){idx=i;best=options;if(best.length===1)break;}}
 if(idx<0){leaves++;
const w=v.map(k=>8-k),[E,n]=G[0],[F,m]=G[1],X=seed(E,n,v),Y=seed(F,m,w),TC=[tree(E,n,v),tree(F,m,w)];
const A=E.map(([a,b],i)=>{const [c,d]=F[i],x=(X[b]-X[a])/2**v[i],y=(Y[d]-Y[c])/2**w[i];
return [...TC[0].map(z=>(z[a]-z[b])/2**v[i]),...TC[1].map(z=>(z[d]-z[c])/2**w[i]),(x-y)/2].reduce(([s,k],v)=>[s|((v&1)<<k),k+1],[0,0])[0];});
let B=new Map();for(let x of A)while(x){let k=x&-x;if(k===1<<25)break;if(!B.has(k)){B.set(k,x);x=0;}else x^=B.get(k);} 
let okay=true;for(let x of A){while(x){let k=x&-x;if(!B.has(k))break;x^=B.get(k);}if(x)okay=false;}
if(okay)lifted.push(v.slice());return null;}
 for(const k of best){v[idx]=k;const out=dfs();if(out)return out;}v[idx]=-1;return null;
}
dfs();if(nodes!==5055||leaves!==441||lifted.length!==1||lifted[0].join()!=="8,8,8,7,7,1,1,0,0,1,0,1,0,3,7,6,4,3,7,8,6,4,8,8")throw Error(JSON.stringify({nodes,leaves,lifted}));

```
