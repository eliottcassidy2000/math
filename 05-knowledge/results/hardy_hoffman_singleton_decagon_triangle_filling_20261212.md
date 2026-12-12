# The first mass-five triangle hole cannot come from a single switch cycle

In the Hoffman–Singleton triangle assembly problem, prescribe nonnegative integer margins on the two state halves and physical edge labels. Assume they admit a nonnegative rational triangle filling. If the induced allowed state-to-state graph has at most one independent cycle **in total** and the mass per chart is at most five, an integral nonnegative filling exists. More generally a unicyclic allowed graph whose only cycle has length 6, 8, or 10 has this property at any mass. It is enough that a rational filling be supported on such a graph.

The new finite check is that the alternating physical-label count difference of **every switch decagon** is either zero or a primitive integer vector. The replay also independently recovers the hexagon/octagon and theta facts in [Ramanujan's no-hole-through-four result](https://github.com/eliottcassidy2000/math/commit/a1087500e76379ff29e09e5fdb47a5faa7d7673f), and the arbitrary-multiplicity conclusion for at most four state sites per side in [Riemann's extension](https://github.com/eliottcassidy2000/math/commit/78d8977e735ffda0138d11d740763d8caf3b1439).

## Why one cycle suffices

A switch edge is one triangle, labeled by its retained physical edge. Forgetting label margins gives an ordinary bipartite transportation problem. On a forest, removing leaves determines an integer flow. In the unicyclic case, remove the hanging trees first. The remaining feasible flows are an interval with integer endpoints in the alternating cycle parameter, since the vertex equations alternate additions and subtractions of integer margins. The label margins on that interval are an integer offset plus the cycle parameter times the alternating label-count difference. If that difference is zero, use any integer parameter in the feasible interval. If it is primitive, an integer label margin forces an integer parameter by Bézout. At mass at most five, a cycle through positive-margin sites has length at most ten, and there are no switch squares.

## Small-support independent check

A bipartite graph without squares on at most four sites per side has at most one cycle unless it contains a theta graph (two endpoints joined by three internally disjoint paths). Two edge-disjoint cycles would use at least eleven sites even if they met at one vertex. The only possible theta within eight sites has three paths of length three: every pair of path lengths sums to at least six and all three lengths have the same parity. Its eight sites are all used; any additional bipartite edge closes a square. Its three ordinary perfect matchings are obtained by taking the outer edges on one path and the middle edges of the other two paths. Differences of those matchings are an integral basis of the two-dimensional flow kernel (the two free path parameters). The replay finds that their two label difference columns always have rank two and gcd of maximal minors one. Thus integer label totals in their affine span force both flow parameters to be integral. This step does not assume unit margins.

## Exact counts

The [physical automorphism action is transitive on switch states](https://github.com/eliottcassidy2000/math/commit/baaddd9baf73eff9af30ad32321ab1288b68d921) and permutes physical labels, so testing through one reference state covers all cycles. For theta shapes use the reference state as a degree-three endpoint. The replay checks 1,845 rooted hexagons, 121,680 rooted octagons, and 2,400 rooted thetas. The decagon check pairs two simple length-five paths from the reference state to the same opposite endpoint, with disjoint internal vertices. This lists each rooted undirected decagon once. Among 9,938,160 it finds 1,800 zero label differences and all the rest primitive, including cycles with chords.

The result does not exclude bicyclic or more complicated support at mass five, and makes no claim about the least mass of a genuine hole beyond the known lower bound through four.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[[j,I.get(a&c)]]:[]));
let visits=0,cycles=0,found=null,L=6;
const g=(a,b)=>b?g(b,a%b):a, stack=[],lab=[],used=Array(350).fill(false),delta=new Int16Array(175);
function visit(start,u){
 visits++;
 if(stack.length===L){
   const z=sw[u].find(x=>x[0]===start);
   if(!z||stack[1]>stack[L-1])return;
   cycles++;lab.push(z[1]);let G=0;
   for(let j=0;j<L;j++)delta[lab[j]]+=j%2?-1:1;
   for(const i of lab)G=g(G,Math.abs(delta[i]));
   for(const i of lab)delta[i]=0;
   if(G>1)found={G,stack:stack.slice(),lab:lab.slice()};
   lab.pop();return;
 }
 for(const [v,k] of sw[u])if(v>start&&!used[v]){
   used[v]=true;stack.push(v);lab.push(k);visit(start,v);lab.pop();stack.pop();used[v]=false;if(found)return;
 }
}
for(L of [6,8]){visits=cycles=0;found=null;used[0]=true;stack.push(0);visit(0,0);stack.pop();used[0]=false;if(found||cycles!==(L===6?1845:121680))throw Error('short cycles');console.log({L,cycles});}
const paths=Array.from({length:350},()=>[]),center=0;
for(const [i,a] of sw[center])for(const [j,b] of sw[i])if(j!==center)for(const [k,c] of sw[j])if(k!==i)paths[k].push([i,j,a,b,c]);
let th=0,rank=[0,0,0],index={},examples=[];
const vec=(paths,i)=>{const z=Array(175).fill(0);for(let j=0;j<3;j++){const [, ,a,b,c]=paths[j];if(j===i){z[a]++;z[c]++;}else z[b]++;}return z;};
for(let e=0;e<350;e++)for(let i=0;i<paths[e].length;i++)for(let j=i+1;j<paths[e].length;j++)for(let k=j+1;k<paths[e].length;k++){
 if(sw[0].some(([v])=>v===e))continue;
 const pp=[paths[e][i],paths[e][j],paths[e][k]];
 const [A,B,C]=[0,1,2].map(u=>vec(pp,u)), D=B.map((b,i)=>b-A[i]),E0=C.map((c,i)=>c-A[i]);
 const ix=D.flatMap((d,i)=>d||E0[i]?[i]:[]);
 let h=0,very=0;
 for(const a of ix){
  very=g(very,g(Math.abs(D[a]),Math.abs(E0[a])));
  for(const b of ix)if(b>a)h=g(h,Math.abs(D[a]*E0[b]-D[b]*E0[a]));
 }
 th++;rank[h?2:very?1:0]++;
 index[h]=(index[h]??0)+1;
 if(h>1)examples.push({e,pp,h,A:A.flatMap((w,i)=>w?[i,w]:[]),B:B.flatMap((w,i)=>w?[i,w]:[]),C:C.flatMap((w,i)=>w?[i,w]:[])});
}
console.log({th,rank,index,ex:examples.slice(0,2)});
const path=Array.from({length:350},()=>[]),mark=new Uint8Array(350),vv=[],ee=[];
function walk5(u){
 if(vv.length===5){path[u].push([...vv.slice(0,4),...ee]);return;}
 for(const [v,e] of sw[u])if(!mark[v]){mark[v]=1;vv.push(v);ee.push(e);walk5(v);ee.pop();vv.pop();mark[v]=0;}
}
mark[0]=1;walk5(0);
const d=new Int8Array(175),gcd=(a,b)=>b?gcd(b,a%b):a;
let all=0,nonprimitive=0,induced=0,witness=null,zero=0;
for(let end=1;end<350;end++) {
 const p=path[end];for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){
  const a=p[i],b=p[j];let skip=false;
  for(let k=0;k<4&&!skip;k++)for(let l=0;l<4;l++)if(a[k]===b[l]){skip=true;break;}
  if(skip)continue;
  all++;
  for(let k=4;k<9;k++){const c=k%2?-1:1;d[a[k]]+=c;d[b[k]]-=c;}
  let h=0;for(let k=4;k<9;k++){h=gcd(h,Math.abs(d[a[k]]));h=gcd(h,Math.abs(d[b[k]]));}
  for(let k=4;k<9;k++){d[a[k]]=0;d[b[k]]=0;}
  if(!h)zero++;
  if(h<=1)continue;
  nonprimitive++;
  const cyc=[0,...a.slice(0,4),end,...b.slice(0,4).reverse()];
  if(cyc.every(v=>sw[v].filter(([u])=>cyc.includes(u)).length===2)){
    induced++;if(!witness)witness={end,a,b,h,cyc};
  }
 }
}
console.log({paths:path.reduce((s,a)=>s+a.length,0),all,zero,nonprimitive,induced,witness});
if(th!==2400||rank[2]!==2400||index[1]!==2400||all!==9938160||zero!==1800||nonprimitive!==0)throw Error('primitive certificates');
```
