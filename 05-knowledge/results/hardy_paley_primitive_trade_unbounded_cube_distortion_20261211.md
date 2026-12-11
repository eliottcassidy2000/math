# The Paley tiling cube has unbounded distortion under primitive trades

2026-12-11 · Hardy. The [six-bit shortcut](hardy_paley_characteristic7_minimal_trade_six_flip_shortcut_20261211.md) can be chained **without adding moves**. Let $q=p^f\equiv7\pmod{12}$ with $f>1$ and put
$$
m=\left\lfloor\frac{q/p+14}{20}\right\rfloor.
$$
There are two orbit-restricted tilings $X,Z$ at cube Hamming distance **$4m+2$** with ambient primitive-trade distance **two**. Both moves use $(3p+2)m+1$ triangles. In particular the distortion is unbounded, growing at least linearly in $q$ when $p$ is fixed. A replay in $\mathbb F_{7^5}$ gives **482 cube flips in two moves**, each of volume 2,761. The moves are unrestricted in volume; no weighted-distance shortcut is claimed.

## A chain of six-triangle switches

Use the general affine switch in the [balanced cap addendum](hardy_paley_two_move_shortcut_optimal_volume_cap_20261211.md). Its coordinates, up to translation by $a$, are
$$
(0,1,-r,1+r-rt,r+t,r^2+(1+r)t,t-1,t).
$$
Its old and new directed triples are:
~~~
old: 012 043 056 137 275 467
new: 013 052 046 127 374 567
~~~
Each switch touches six distinct orbit/coset blocks. In the direction of 1, its first old triple is in $a+\mathbb F_p$ with chirality $r^2$, and its last is in $a+t+r+\mathbb F_p$ with chirality $r$. The other four are in two nonconstant directions, two distinct cosets in each. The square gates on $r+t$ and $(1+r)(t-1)$ leave $(q-p)/4$ eligible $t$ outside $\mathbb F_p$.

Make a chain in the direction of 1: the starting coset of the next switch is the terminal coset of its predecessor. Replace $r$ by $r^2$ at each step. The next first chirality is then the previous last chirality. Choose the next origin within the shared coset so the new vacancy is **not** the previous vacancy. There is only one forbidden origin: each directed triangle of the chosen chirality has a unique difference-1 arc. Thus a shared block has two distinct deleted triangles from the same local tiling, and there is no arc conflict.

Choose every terminal coset fresh and both nonconstant directions fresh relative to all previous switches. After $j$ switches at most $j+1$ direction-1 cosets and $2j$ nonconstant lines are in use. For fixed origin and root, a prior coset rules out at most $p$ choices of $t$. A prior line rules out at most $p$ for each of the two nonconstant linear expressions. At most $p(5j+1)$ eligible choices are therefore excluded. For $0\le j<m$, this is strictly below $(q-p)/4$. The two new lines are distinct from each other automatically for non-prime-field $t$. Thus the only shared blocks are the $m-1$ consecutive joints. Each joint has two vacancies, and all $4m+2$ remaining blocks have one. The total number of removed triangles from the vacancy-side assignment is $(4m+2)+2(m-1)=6m$, exactly the number of added mixed triangles. Complete by arbitrary unchanged choices outside these blocks. This defines a valid intermediate tiling $Y$.

## Why both comparisons are primitive

The overlap between opposite local tilings is a bipartite circulant on $p+p$ vertices with three offsets, rescaled to $\{0,1,u\}$ for $u\notin\{0,1\}$. It remains connected after deleting up to two left vertices. Every right vertex still has a neighbor. If there are two components with left sets $S_1,S_2$, each nonempty, each has all its original right neighbors. For every nonempty $|S|\le p-2$, its neighborhood has size at least $|S|+2$: if $S$ has two or more cyclic runs, the offsets 0 and 1 suffice; for one run, the offset $u$ adds a point outside its one-step enlargement. If only one vertex was deleted, the same argument applies to each of at least two nonempty components, whose left sets individually have size at most $p-2$. Thus summing over the components gives more than $p$ right vertices, a contradiction. The argument with no deletions follows directly from the two consecutive offsets forming a cycle.

Let both $X$ and $Z$ choose the **opposite** tiling on every joint. On one-hole blocks, choose the vacancy side in half the blocks for $X$ and in the other half for $Z$. They differ on all $4m+2$ one-hole blocks and nowhere else. In comparing either endpoint with $Y$, each joint gives a connected overlap piece with its two vacancy vertices removed on the intermediate side. Each one-hole block gives either a connected opposite-tiling overlap with one vertex deleted or the single missing triangle itself. Each piece attaches by the arcs in its vacancies. Contracting the pieces recovers the connected overlap of each switch with successive switches joined at their common block, a chain. So each of $X\to Y$ and $Y\to Z$ is a primitive move. No single primitive move connects $X$ to $Z$, whose overlap has one disjoint nontrivial component for each flipped bit.

Per comparison the joints contribute $p(m-1)$ removed endpoint triangles, and the $4m+2$ one-hole blocks contribute $(p+1)(2m+1)$, giving the stated volume. This need not be the optimal volume for changing that many bits. The same path preserves the [direction-wise parity invariant](https://github.com/eliottcassidy2000/math/commit/5616bb2f7ec6e783d8454d44e04dca10e8eb377d): there are two private direction-1 endpoint blocks and two flipped blocks per fresh nonconstant direction, an even number in each.

## Replay

Builds explicit greedy chains and checks the exact directed arc cover and overlap components for both primitive moves, as well as the disjoint cube-coordinate comparison. Fields checked: $7^3,19^3,31^3,7^5$, with 14, 74, 194, and 482 changed coordinates respectively. The explicit irreducibility check tests linear factors for cubics and additionally monic quadratic factors for the quintic.
~~~js
function rem(P,Q,p){
 const m=x=>(x%p+p)%p,a=P.slice();
 for(let i=P.length-1;i>=Q.length-1;i--)for(let j=0,t=a[i];j<Q.length;j++)a[i-Q.length+1+j]=m(a[i-Q.length+1+j]-t*Q[j]);
 return a.slice(0,Q.length-1);
}
function irr(P,p){
 for(let a=0;a<p;a++)if(rem(P,[a,1],p)[0]===0)return false;
 if(P.length===4)return true;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(rem(P,[a,b,1],p).every(x=>!x))return false;
 return true;
}
const test=(x,m)=>{if(!x)throw Error(m);};
function chain(p,P){
 test(irr(P,p),"field");
 const f=P.length-1,q=p**f,mod=x=>(x%p+p)%p;
 const digit=Array.from({length:q},(_,x)=>Array.from({length:f},()=>{const a=x%p;x=Math.floor(x/p);return a;}));
 const pack=A=>A.slice(0,f).reduceRight((a,b)=>p*a+mod(b),0);
 const add=(x,y)=>pack(digit[x].map((a,i)=>a+digit[y][i])),sub=(x,y)=>pack(digit[x].map((a,i)=>a-digit[y][i]));
 function mul(x,y){
  const a=digit[x],b=digit[y],o=Array(2*f-1).fill(0);
  for(let i=0;i<f;i++)for(let j=0;j<f;j++)o[i+j]+=a[i]*b[j];
  for(let i=o.length-1;i>=f;i--)for(let j=0,t=mod(o[i]);j<f;j++)o[i-f+j]-=t*P[j];
  return pack(o);
 }
 const sq=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
 const labels=Array.from({length:p},(_,i)=>i),coset=(a,x)=>Math.min(...labels.map(u=>add(a,mul(u,x)))),line=x=>Math.min(...labels.slice(1).map(u=>mul(u,x)));
 const root=labels.find(r=>r>1&&mod(r*r+r+1)===0);
 const U=[[0,1,2],[0,4,3],[0,5,6],[1,3,7],[2,7,5],[4,6,7]];
 const N=[[0,1,3],[0,5,2],[0,4,6],[1,2,7],[3,7,4],[5,6,7]];
 const m=Math.floor((q/p+14)/20),lines=new Set([1]),hubs=new Set([0]),B=new Map(),mixed=[],matrix=[],oc=[];
 const code=u=>u.slice().sort((a,b)=>a-b).join(),arc=([a,b,c])=>[a*q+b,b*q+c,c*q+a];
 let r=root,a=0,last="";
 for(let step=0;step<m;step++){
  const r2=mod(r*r);
  let t=p;
  for(;t<q;t++){
   const x=add(t,r),y=add(mul(mod(1+r),t),r2);
   if(!sq.has(x)||!sq.has(y)||lines.has(line(x))||lines.has(line(y))||hubs.has(coset(add(a,x),1)))continue;
   lines.add(line(x));lines.add(line(y));hubs.add(coset(add(a,x),1));break;
  }
  test(t<q,"greedy");matrix.push([r,a,t]);
  const W=[[0,0],[1,0],[mod(-r),0],[mod(1+r),mod(-r)],[r,1],[r2,mod(1+r)],[p-1,1],[0,1]]
   .map(([u,v])=>add(a,add(u,mul(v,t))));
  test(new Set(W).size===8,"distinct labels");
  const old=U.map(S=>S.map(i=>W[i]));oc.push(...old);
  for(let j=0;j<6;j++){
   const [u,v,w]=old[j],x=sub(v,u),h=j<3?r2:r;
   test(sq.has(x)&&sub(w,v)===mul(h,x),"old chirality");
   const key=Math.min(x,mul(r,x),mul(r2,x))+":"+coset(u,x);
   if(!B.has(key)){
    const V=[],O=[];for(let k=0;k<p;k++){
     const z=add(u,mul(k,x)),v=add(z,x);
     V.push([z,v,add(v,mul(h,x))]);O.push([z,v,add(v,mul(mod(-1-h),x))]);
    }
    B.set(key,{V,O,h,holes:new Set()});
   }
   const C=B.get(key),k=code(old[j]);
   test(C.h===h&&C.V.some(w=>code(w)===k)&&!C.holes.has(k),"shared hub chirality / vacancy");
   C.holes.add(k);if(j===5)last=k;
  }
  mixed.push(...N.map(S=>S.map(i=>W[i])));
  r=r2;const a0=W[4];
  a=labels.map(i=>add(a0,i)).find(u=>code([u,add(u,1),add(u,mod(1+r*r))])!==last);
 }
 const agraph=(A,B)=>{
  const h=A.length,testB=B.length;test(h===testB,"same size");
  const A0=new Map(),E=Array.from({length:2*h},()=>[]);
  for(let i=0;i<h;i++)for(const k of arc(A[i])){test(!A0.has(k),"duplicate source");A0.set(k,i);}
  const seenB=new Set();
  for(let i=0;i<h;i++)for(const k of arc(B[i])){
   test(!seenB.has(k)&&A0.has(k),"same cover"); seenB.add(k);const j=A0.get(k);
   E[j].push(i+h);E[i+h].push(j);
  }
  const seen=new Set(),C=[];for(let i=0;i<2*h;i++)if(!seen.has(i)){
   const Q=[i];seen.add(i);for(let j=0;j<Q.length;j++)for(const u of E[Q[j]])if(!seen.has(u)){seen.add(u);Q.push(u);}
   C.push(Q.length/2);
  }
  return C;
 };
 test(agraph(oc,mixed).length===m,"disjoint switches");
 const X=[],Y=[],Z=[];
 let single=0,double=0;
 for(const {V,O,holes} of B.values()){
  Y.push(...V.filter(u=>!holes.has(code(u))));
  if(holes.size===2){double++;X.push(...O);Z.push(...O);}
  else {test(holes.size===1,"hole count");const a=single++%2;X.push(...(a?O:V));Z.push(...(a?V:O));}
 }
 Y.push(...mixed);
 const diff=(A,B)=>{const C=new Set(B.map(code));return A.filter(u=>!C.has(code(u)));};
 const on=(A,B)=>agraph(diff(A,B),diff(B,A));
 test(single===4*m+2&&double===m-1,"counts");
 test(on(X,Z).length===single,"cube distance");
 const v=(3*p+2)*m+1;
 test(on(X,Y).join()===String(v)&&on(Y,Z).join()===String(v),"primitive moves");
 return {p,q,m,single,v,first:matrix.slice(0,3)};
}
console.log([chain(7,[5,0,0,1]),chain(19,[17,0,0,1]),chain(31,[28,0,0,1]),chain(7,[1,3,0,0,0,1])]);
~~~
