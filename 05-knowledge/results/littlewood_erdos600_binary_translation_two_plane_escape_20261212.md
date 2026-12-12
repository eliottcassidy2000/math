# No connected binary trap fixed by a translation two-plane

**Theorem.** On the 81-point affine-polar base, every connected triangle-preserving double cover whose binary gauge class is fixed by a translation subgroup of dimension at least two admits an edge with one or two old triangle witnesses. This removes the hyperplane requirement of the [earlier binary symmetry theorem](https://github.com/eliottcassidy2000/each-problem/blob/ce7a57fd1fae13ff62646ca6382a47ad8a0d5b82/erdos-600/binary-cover-translation-hyperplane-escape.md). The [permutation-block packing](https://github.com/eliottcassidy2000/math/blob/9db1b670a878637d192e9c5e5e18ac881ae27d95/05-knowledge/results/littlewood_erdos600_permutation_block_peeling_20261212.md) then gives two simultaneous full deck matchings, or 2N/81 extra edges at cap two. This does not settle unrestricted binary escape or [Erdős #600](https://www.erdosproblems.com/600).

## Quotient the vertices rather than enumerate gauge classes

The base is $V=\mathbb F_3^4$, with adjacency at nonzero singular difference for $Q(a,b,c,d)=ab+c^2+d^2$. Every edge lies in a unique old triangle and every base gap has six length-two routes. The binary voltage on these edges is flat around each old triangle. Binary covers with a nonzero voltage class are connected; the zero class yields two disconnected copies.

Suppose the class is invariant under translations by a two-plane $H$. Sum all nine translates of a representative over $\mathbb F_2$. This produces an $H$-invariant representative of the same class, because nine is odd. For two invariant representatives which differ by a gauge, averaging that gauge gives an invariant potential. Thus the nine quotient vertices suffice for both cochains and gauge.

Use one chosen orientation per singular direction and one bit per direction and quotient start (90 initial bits). Reverse a step by reading the same oriented bit at its other endpoint. Impose all triangle equations and gauge-normalize along a tree of the nine quotient vertices. This fixes all gauge freedom: a remaining potential is constant along the connected tree, hence has zero coboundary. This chart describes only translation invariance, not an affine position ansatz.

There are 130 translation two-planes. Generate them by all independent spanning pairs and close each orbit under the 60 reflections in nonsingular vectors. A reflection sends $x$ to $x-P(x,v)v/Q(v)$ for $P(x,v)=Q(x+v)-Q(x)-Q(v)$. The replay obtains four orbits, so the argument needs no classification of orthogonal groups. The order of the four rows is the order of first representatives in the replay.

| Orbit size | Number of vectors of norms 0, 1, 2 in the plane | Gauge-normalized dimension | Branch-and-propagate nodes |
|---:|:---:|---:|---:|
| 45 | 5, 2, 2 | 40 | 41 |
| 20 | 3, 6, 0 | 46 | 65 |
| 20 | 3, 0, 6 | 46 | 557 |
| 45 | 1, 4, 4 | 52 | 445 |

## Exact trap search

Over a gap take the XOR of each of the last five route bits with the first route bit. If there is no eligible pair, the six raw route bits have weight 0, 3 or 6. Normalizing by the first entry turns this into precisely 11 allowed five-bit words: zero and the ten weight-three words. Conversely, anything outside that set is an escape. It suffices to impose 30 unoriented nonsingular directions at 9 starts, so there are 270 such constraints on a quotient.

The replay keeps affine row echelon equations over $\mathbb F_2$, including the initial tree and triangle equations. At a candidate constraint, row-reduce the five route differences modulo the current equations. Linear dependencies among the reduced coefficient rows specify exactly which of the 32 five-bit patterns can occur in this affine search node. Intersect with the 11 allowed patterns. An empty intersection kills the node; an intersection of size one forces all five rows. Otherwise branch over the individually consistent allowed patterns of a constraint that excludes at least one otherwise possible pattern. If no such constraint remains, every assignment in the current affine space meets all the gap tests. The search accepts that terminal space only if it is the single zero assignment; otherwise it reports a nonzero witness. It tracks and rejects any early termination at the safety cap. The table gives the exact number of recursive nodes, with one zero leaf and no nonzero witness in each orbit.

This exploits dependencies among the route readings; directly enumerating the $2^{52}$ largest quotient is not required.

```js
const geometry = ()=>{
const N=81,V=Array.from({length:N},(_,i)=>[1,3,9,27].map(j=>Math.floor(i/j)%3)), m=x=>(x%3+3)%3, en=a=>a.reduce((x,z,i)=>x+m(z)*3**i,0), add=(i,j)=>en(V[i].map((x,k)=>x+V[j][k])), neg=i=>en(V[i].map(x=>-x)), sub=(i,j)=>add(i,neg(j)), Q=([a,b,c,d])=>m(a*b+c*c+d*d), n=i=>Q(V[i]), dot=(i,j)=>m(V[i].reduce((z,x,k)=>z+x*V[j][k],0)), pair=(i,j)=>m(n(add(i,j))-n(i)-n(j)), scale=(i,s)=>s===0?0:s===1?i:neg(i);
const geom={N,V,m,en,add,neg,sub,n,dot,pair,scale};
const planes=new Map();for(let i=1;i<N;i++)for(let j=i+1;j<N;j++){if(j===neg(i))continue;const H=[0,i,neg(i),j,neg(j),add(i,j),sub(i,j),sub(j,i),neg(add(i,j))].sort((x,y)=>x-y);const key=H.join();if(!planes.has(key))planes.set(key,H);}
const refl=V.flatMap((_,i)=>n(i)?[V.map((_,x)=>sub(x,scale(i,m(pair(x,i)*n(i)))))]:[]);
let todo=new Map(planes), reps=[];for(const [key,H] of todo){const orb=[H];todo.delete(key);for(const s of orb)for(const r of refl){const t=s.map(v=>r[v]).sort((x,y)=>x-y),key=t.join();if(todo.delete(key))orb.push(t);}reps.push({H,count:orb.length,norm:[0,1,2].map(q=>H.filter(i=>n(i)===q).length)});}
return {geom,reps};
};
const instance = ({geom,reps},H)=>{
const {N,V,add,neg,sub,n}=geom,G=V.map((_,i)=>V.map((_,j)=>i!==j&&n(sub(i,j))===0)), U=V.flatMap((_,i)=>G[0][i]&&i<neg(i)?[i]:[]), W=V.flatMap((_,i)=>i&&i<neg(i)&&!G[0][i]?[i]:[]), rep=V.map((_,i)=>Math.min(...H.map(h=>add(i,h)))), R=[...new Set(rep)], m=U.length*R.length, keys=R.map((_,i)=>i), one=1n<<BigInt(m), bits=Array.from({length:m},(_,i)=>1n<<BigInt(i));
const vb=(u,x)=>{const j=U.indexOf(u);return j>=0?bits[R.length*j+R.indexOf(rep[x])]:vb(neg(u),add(x,u));};
const P=new Map(), initial=[], rows=[];let seen=new Set([0]), queue=[0];
for(const x of queue)for(let u=0;u<N;u++)if(G[0][u]){const y=rep[add(x,u)];if(seen.has(y))continue;queue.push(y);seen.add(y);initial.push(vb(u,x));}
for(const u of U)for(const x of R)initial.push(vb(u,x)^vb(u,add(x,u))^vb(u,add(x,add(u,u))));
for(const w of W){const route=V.flatMap((_,u)=>G[0][u]&&G[0][sub(w,u)]?[u]:[]);for(const x of R){const z=route.map(u=>vb(u,x)^vb(sub(w,u),add(x,u)));rows.push({w,x,mask:z.slice(1).map(q=>q^z[0])});}}
return {one,initial,rows,m};
};
const solve = (ins,cap=1e6)=>{
const {m,one,initial,rows}=ins, varmask=one-1n, P=new Map(), bitcount=i=>i.toString(2).replace(/0/g,"").length,allowed=Array.from({length:32},(_,i)=>i).filter(i=>i===0||bitcount(i)===3);
function add(z){for(let w=z&varmask;w;w=z&varmask){const b=w&-w,p=P.get(b);if(p)z^=p;else{P.set(b,z);return b;}}return z===0n?0n:one;}
function red(z){let w=z&varmask;while(w){const b=w&-w,p=P.get(b);if(p){z^=p;w=(z&varmask)&~(b-1n);}else w^=b;}return z;}
for(const z of initial)if(add(z)===one)throw Error("initial inconsistent");
const memo=rows.map(o=>o.mask.map(red));
let nodes=0,dead=0,sol=null,zeros=0,capReached=false;
function select(){
let best=null,bscore=1e9;
for(let j=0;j<memo.length;j++){
const t=memo[j], b=[], d=[];let rank=0;
for(let k=0;k<5;k++){let z=red(t[k]),aux=1<<k;
for(const item of b)if(z&item[0]){z^=item[1];aux^=item[2];}
const v=z&varmask;
if(v){b.push([v&-v,z,aux]);rank++;}
else d.push([aux,z===one]);}
if(!d.length){if(bscore>2.51){best={j,a:allowed};bscore=2.51}continue;}
const a=allowed.filter(x=>d.every(([p,v])=>((0x6996>>(((p&x)^((p&x)>>4))&15))&1)===+v));
if(!a.length)return false;
if(a.length===1 && rank)return {j,a};
if(rank&&a.length<2**rank){const score=(a.length-1)/(rank+.01);if(score<bscore){bscore=score;best={j,a};}}
}return best;
}
function walk(){
nodes++;const b=select();
if(nodes>cap){capReached=true;return true;}
if(!b){if(b===false){dead++;return false;}
if(P.size!==m){ // remaining directions are genuinely unconstrained
 const probe=Array.from(P.values()).some(x=>x&one);
 if(probe||P.size<m){sol=[...P].map(x=>x.map(y=>y.toString()));return true;}
}
if([...P.values()].some(x=>x&one)){sol=[...P].map(x=>x.map(y=>y.toString()));return true;}
zeros++;return false;}
for(const a of b.a){const added=[];let ok=true;for(let k=0;k<5;k++){const p=add(memo[b.j][k]^(a>>k&1?one:0n));if(p===one){ok=false;break;}if(p)added.push(p);}if(ok&&walk())return true;for(const p of added)P.delete(p);}
return false;}
walk();return {nodes,dead,sol,zeros,capReached};
};
const g=geometry();
if(g.reps.map(x=>x.count).join()!=="45,20,20,45")throw Error("incomplete symmetry reduction");
const expected=[41,65,557,445];
for(const [i,r] of g.reps.entries()){
  const a=solve(instance(g,r.H),500000);
  console.log(r,a);
  if(a.zeros!==1 || a.sol || a.capReached || a.nodes!==expected[i])throw Error("trap check");
}
```
