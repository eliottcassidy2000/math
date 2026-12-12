# Forbidden nonagons still cost 19 in the full comparison board

[Lagrange's 72 nonagon cuts](https://github.com/eliottcassidy2000/math/commit/cc8af1af90cd88eb81f273914a327dd2337a5e4a) need 19 triangles in the depth-123 five-factor tensor block and have 108 in-block minima. Allowing the lower comparison rows **does not reduce the cost**. It can add exact alternative fills: in the representative chart, insert the frozen zero as the fourth or fifth coordinate (one-based), and every one of the 72 cuts has 324 full-board minima, consisting of 108 tensor minima and 216 exterior minima.

## No cheaper exterior path

Use the [top coefficient retraction](gilbreath_tensor_top_retraction_all_minimum_fills_20261212.md). Split any fill into top triangles, exterior-only triangles, and mixed triangles. A mixed triangle has one top flag and an antipodal pair outside; the pair belongs to a matching, and exactly one endpoint projects to zero. Every mixed triangle projects to zero at the triangle-chain level. Let c be the number of mixed triangles.

The XOR of the top flags on mixed triangles is zero: sum the flag identities of all exterior-only triangles, whose exterior boundary consists of the matching endpoints of the mixed triangles. Thus when c≤2 their top contribution cancels as a *formal boundary* (if there are two, their top flag is the same). The top triangles alone must then fill the forbidden boundary, needing at least 19. If c≥3 and the entire fill has length at most 17, projection would give an unbanned tensor fill of size at most 14, below the [ordinary nonagon minimum 15](gilbreath_tensor_nonagon_orbits_and_full_board_fill_costs_20261212.md). Parity excludes 18. The on-block witness gives 19.

## Classification of exterior equality

A length-19 fill with exterior triangles has c≥3. Projection cannot drop below 15, so c≤4. The c zero-projecting endpoints of its mixed matching edges are distinct. They cannot meet any exterior-only triangle whose image is a nondegenerate top triangle (the latter has three nonzero projections). Thus at least ceil(c/3) exterior-only triangles have to collapse. In particular c=4 is impossible. For c=3 there is exactly one such collapsed triangle; it uses the three zero-projecting endpoints. There can be no further losses in the projection, which has exactly 15 triangles.

The other three matching endpoints have nonzero projections; their three images are the distinct top flags of one triangle Q. The exterior-only triangles projecting nondegenerately contribute a top fill of Q. There must be exactly one: replacing several by Q would give an unbanned tensor fill of the original nonagon with fewer than 15 triangles. So the exterior detour consists of three mixed triangles, one exterior triangle on the low endpoints, and one exterior triangle on the high endpoints. Its complement is a legal top subchain of 14 triangles. Adding Q to that complement recovers an ordinary 15-fill, with Q necessarily the unique forbidden triangle. This argument is reversible.

## Counts with a frozen coordinate marked

For each top triangle Q, choose one mixed matching edge per vertex and check that the six endpoints split into their zero-projection and nonzero-projection triangles. The depth-123 board has 217 top triangles admitting two exterior detours, and 188 with none. Combine that table with the 108 ordinary fills, each of which contains exactly one banned Q by Lagrange's local dictionary. The 108 tensor-only detours always remain available. Using the standard nine-word representative in the four-factor chart, and inserting any one frozen symbol at any one of five locations, the full count ranges from 108 to 324 among the 72 cuts; the two frozen-zero embeddings stated above attain 324 uniformly. The replay prints the full fifteen histograms for that representative. It does not claim those histograms are invariant under arbitrary relabelings of the tensor chart inside the full comparison board.

This is a literal comparison-complex calculation with forbidden triangles, not a cutoff for actual prime gaps.

## Replay

```js
console.log((()=>{

const sub=n=>{const a=[];for(let i=n;;i=(i-1)&n){a.push(i);if(!i)return a;}},r=92,d=93,K=61,T=123;
const raw=(k,i)=>sub(i).filter(j=>k+j<d).reduce((v,j)=>v|(1n<<BigInt(k+j)),0n);
const rows=[];for(let k=2;k<=r;k++){const q=2**Math.ceil(Math.log2(d-k));rows[k]=sub((T+1-k)%q).map(i=>raw(k,i));}
const top=new Set(rows.slice(K).flat()),edge=new Map();
for(let k=2;k<K;k++){
 const A=rows[k];for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
  const a=A[i],b=A[j],z=a^b;if(top.has(z)){const D=edge.get(z)??[];D.push([a,b]);edge.set(z,D);}
 }
}
const W=[];function gen(w,m,i){if(w.length===5){W.push([w,raw(r-m,i)]);return;}for(let a=0;a<3;a++)gen([...w,a],m+(a?1<<w.length:0),i+(a===2?1<<w.length:0));}gen([],0,0);
const number=w=>w.reduce((a,b)=>3*a+b,0);
const line=[];for(let i=0;i<W.length;i++)for(let j=0;j<5;j++)if(W[i][0][j]===0){
 const A=[0,1,2].map(v=>W[number(W[i][0].map((u,k)=>j===k?v:u))]);line.push(A);
}
const res={};for(const Q of line){
 const X=Q.map(q=>edge.get(q[1])??[]);
 let count=0;
 for(const a of X[0])for(const b of X[1])for(const c of X[2])for(let i=0;i<2;i++)for(let j=0;j<2;j++)if((a[0]^b[i]^c[j])===0n)count++;
 const n=count;res[n]=(res[n]??0)+1;
}
return res;
})());
console.log((()=>{

const sub=n=>{const a=[];for(let i=n;;i=(i-1)&n){a.push(i);if(!i)return a;}},r=92,d=93,K=61,T=123;
const raw=(k,i)=>sub(i).filter(j=>k+j<d).reduce((v,j)=>v|(1n<<BigInt(k+j)),0n);
const rows=[];for(let k=2;k<=r;k++){const q=2**Math.ceil(Math.log2(d-k));rows[k]=sub((T+1-k)%q).map(i=>raw(k,i));}
const top=new Set(rows.slice(K).flat()),edge=new Map();
for(let k=2;k<K;k++){
 const A=rows[k];for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
  const a=A[i],b=A[j],z=a^b;if(top.has(z)){const D=edge.get(z)??[];D.push([a,b]);edge.set(z,D);}
 }
}
const W=Array.from({length:81},(_,i)=>[27,9,3,1].map(k=>(i/k|0)%3));
const key=w=>w.reduce((s,x)=>3*s+x,0), B=['0000','0111','0222','1012','1120','1201','2021','2102','2210'].map(x=>key([...x].map(Number)));
const L=[],touch=Array.from({length:81},()=>[]), bit=i=>1n<<BigInt(i);
for(let p=0;p<81;p++)for(let j=0;j<4;j++)if(!W[p][j]){
 const Q=[0,1,2].map(x=>key(W[p].map((a,i)=>i===j?x:a)));
 const index=L.length;L.push({Q,j,b:Q.find(i=>B.includes(i)),m:Q.reduce((s,z)=>s|bit(z),0n)});
 for(const i of Q)touch[i].push(index);
}
const F=[], pack=[];
function fill(m,k){
 if(!m){F.push(pack.slice());return;}
 if(k===6)return;
 const p=W.findIndex((_,i)=>Boolean(m&bit(i)));
 for(const j of touch[p])if(L[j].b===undefined&&(m&L[j].m)===L[j].m){
  pack.push(j);fill(m^L[j].m,k+1);pack.pop();
 }
}
function choose(i,m){
 if(i===9){fill(m,0);return;}
 for(const j of touch[B[i]]){pack.push(j);choose(i+1,m|(L[j].m^bit(B[i])));pack.pop();}
}
choose(0,0n);


function exterior(line,axis,v){
 const Q=line.map(i=>{const w=W[i].slice();w.splice(axis,0,v);let m=0,s=0;for(let j=0;j<5;j++)if(w[j]){m|=1<<j;if(w[j]===2)s|=1<<j;}return raw(92-m,s);});
 const E=Q.map(q=>edge.get(q)??[]);let c=0;
 for(const a of E[0])for(const b of E[1])for(const d of E[2])for(let i=0;i<2;i++)for(let j=0;j<2;j++)if((a[0]^b[i]^d[j])===0n)c++;
 return c;
}
const tbl=[];
for(let i=0;i<5;i++)for(let c=0;c<3;c++){
 const hist={};const C=L.map(l=>exterior(l.Q,i,c));
 for(const v of B)for(const j of touch[v])for(const w of L[j].Q)if(w!==v){
  const banned=new Set([...touch[v],...touch[w]].filter(k=>k!==j));
  let add=0;for(const f of F){const k=f.filter(t=>banned.has(t));if(k.length!==1)throw Error("local ban");add+=C[k[0]];}
  hist[add+108]=(hist[add+108]||0)+1;
 }
 tbl.push([i,c,hist]);
}
return tbl;

})());
```
