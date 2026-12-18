# Two-coordinate domino descent by one Boolean branch and affine gluing

The [mixed singleton criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b699d064e244637b47fcd3d97b54403f00b5fa1f/sources/split-witt-two-coordinate-mixed-mark-singleton-exact-criterion.md), [alternating path/cycle law](https://github.com/eliottcassidy2000/abstract-structures/blob/4fce88e339aa755ee0744cb7a29ed472a14daea0/abstract-concepts/split-witt-two-coordinate-mixed-path-and-cycle-law.md), and [domino/list criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/91b2a3353352324353153406afc29ee11ddc5c03/sources/split-witt-two-coordinate-double-fiber-domino-descent.md) give the local relations. The remaining choices can be combined: **condition only on the suffix-parity bit of each singleton distance-one component. All remaining variables, including both bits of every double component, are then one affine system over F₂.** This gives an exact rank-sum count of the complete lifts, not just feasibility or a product of separate list counts.

## Exact compiler and count

Let P be a set of distinct base words, D⊂P the prescribed double fibers, and J a named matching of base distance-one contacts among the singleton fibers S=P\D. Denote projected distance i by E_i. Doubles are forbidden incident to E₁. Every double is a domino in the two-bit suffix square, so its vertical contact makes both its points unmarkable; no fiber can hold three points. The available mark count for any lift is exactly |S|−2|J| on |S|+2|D| centers.

Write the two-bit suffix in the parity gauge c=f+parity(base)·11, and use coordinates (t,p), where t is its two-bit parity and p its first bit. Complementation keeps t and flips p.

* **Singletons.** On an E₁ edge the gauge difference is 11 on J and 00 off J. Therefore t is constant on every component C of E₁ in S. An offset e(v) obtained by integrating the J bits gives p(v)=u_C+e(v). A nonzero J cycle sum rejects immediately.
* **Doubles.** A domino has the equation p=β+i·t for some i,β∈F₂, without making a choice of t. Across an E₂ edge joining two doubles their dominoes must be complementary, which means equal i and opposite β. Reject a nonbipartite double graph. For a connected double component R write β(v)=w_R+q(v) using a fixed bipartition, with i_R unassigned.
* **Singleton–singleton E₂.** If their t bits differ, the suffixes already differ. Otherwise insert the linear equation p(u)+p(v)=1.
* **Double–singleton E₂.** At the singleton's t, the forbidden domino has one color. The singleton must use the other one: p(v)+w_R+i_R·t=1+q(u).

The only product between two undetermined bits is i_R·t. Fix the t bits of singleton components and this disappears, so there is no need to enumerate dominoes or four-color assignments independently. If there are s singleton E₁ components and b double E₂ components, there are s+2b residual variables. Let r(t) be the rank of the residual coefficient matrix. The exact lift count is the sum of 2^(s+2b−r(t)) over consistent t assignments. Different assignments give disjoint sets of lifts and each solution specifies actual unordered suffix sets. It can be evaluated in O(2^s |P|³) Boolean operations for all fixed multiplicities and named J, with no factor exponential in b. The sum may be exponential in s; this is not a polynomial-time solution of the unrestricted coloring problem.

## A minimal coupled obstruction: a double hub around singleton pentagon

In the labelled four-vertex tournament edit cube fix one arc, index the other five by a pentagon, and use the five rim words with two ones on each pentagon edge. Consecutive rim words meet in one arc and are at distance two; nonconsecutive words are at distance four. Include the reference orientation as a hub (word zero), distance two from every rim vertex. There is no E₁, every rim is singleton, and the hub is the sole double.

The double graph is trivially bipartite. The rim alone is three-colorable. However the double hub forbids the same two colors on every rim vertex and forces its five-cycle to be two-colored. Thus no simultaneous lift exists. Every proper selection of rim vertices lifts, as does the full six-vertex support if the hub is made single. In fact each rim deletion leaves **8** named lifts (4 dominoes and 2 alternating colorings), and the full all-singleton wheel has **120** (4 hub colors times 30 proper colorings of the 5-cycle in three colors). The hub obstruction is different from an odd cycle of doubles or an E₁ cycle; it is a joint list obstruction not seen in either subgraph. Deleting any one rim vertex gives the same exact count.

## Archive transfers

- The [signed hidden mixed-direction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) suggests retaining the one term the two marginal tests miss: i_R·t is precisely the double-axis/singleton-parity interaction. Conditioning one side, rather than ranging over both, turns it into a linear read.
- [Rule 30 across-fold seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) preserve a shared address beyond independent prefix reads. Here the matching is integrated first and the forbidden colors are then tested in that same gauge. A four-vertex tournament arc XOR is an edit of a named coordinate, not a quotient by isomorphism.
- The [fixed-short ledger and separator counting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) distinguish a valid separator report from its number of completions. Here the available number is an exact affine dimension, and conditioning on parity rather than both bits yields the complete rank sum.

The following JavaScript compares the rank sum with explicit suffix placement in all named matching and multiplicity configurations on sub-supports of the square, 500 deterministic dimension-three samples, and the hub fixture. The argument itself is not restricted to those dimensions.

```js
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const key=(a,b)=>a<b?a+','+b:b+','+a;
const pairs=(P,k)=>P.flatMap((x,i)=>P.slice(i+1).filter(y=>wt(x^y)===k).map(y=>[x,y]));
function components(P,edges){
 const adj=new Map(P.map(x=>[x,[]]));
 for(const [u,v,b] of edges){adj.get(u).push([v,b]);adj.get(v).push([u,b]);}
 const idx=new Map(),offset=new Map();let n=0;
 for(const x of P)if(!idx.has(x)){
  idx.set(x,n++);offset.set(x,0);
  const queue=[x];
  for(const u of queue)for(const [v,b] of adj.get(u)){
   const d=offset.get(u)^b;
   if(idx.has(v)){if(offset.get(v)!==d)return null;}
   else{idx.set(v,idx.get(u));offset.set(v,d);queue.push(v);}
  }
 }
 return {idx,offset,n};
}
function count(P,D,J){
 const S=P.filter(x=>!D.has(x)),E1=pairs(P,1),E2=pairs(P,2);
 if(E1.some(([u,v])=>D.has(u)||D.has(v)))return 0n;
 const deg=new Set();
 for(const [u,v] of E1)if(J.has(key(u,v))){
  if(deg.has(u)||deg.has(v))return 0n;
  deg.add(u);deg.add(v);
 }
 const A=components(S,E1.map(([u,v])=>[u,v,+J.has(key(u,v))]));
 const B=components([...D],E2.filter(([u,v])=>D.has(u)&&D.has(v)).map(([u,v])=>[u,v,1]));
 if(!A||!B)return 0n;
 const v=A.n+2*B.n, rhs=1n<<BigInt(v), maskOf=i=>1n<<BigInt(i);
 let total=0n;
 for(let code=0n;code<1n<<BigInt(A.n);code++){
  const bit=x=>Number(code>>BigInt(A.idx.get(x))&1n), row=new Map();
  let quit=false;
  for(const [uu,vv] of E2){
   let u=uu,w=vv, x=0n, b;
   if(D.has(u)&&D.has(w))continue;
   if(D.has(w))[u,w]=[w,u];
   if(D.has(u)){
    x=maskOf(A.idx.get(w))^maskOf(A.n+2*B.idx.get(u));
    if(bit(w))x^=maskOf(A.n+2*B.idx.get(u)+1);
    b=1^A.offset.get(w)^B.offset.get(u);
   }else{
    if(bit(u)!==bit(w))continue;
    x=maskOf(A.idx.get(u))^maskOf(A.idx.get(w));
    b=1^A.offset.get(u)^A.offset.get(w);
   }
   if(b)x^=rhs;
   let pivot=0;
   while(x&(rhs-1n)){
    while(!(x&maskOf(pivot)))pivot++;
    if(!row.has(pivot)){row.set(pivot,x);break;}
    x^=row.get(pivot);
   }
   if(x===rhs){quit=true;break;}
  }
  if(!quit)total+=1n<<BigInt(v-row.size);
 }
 return total;
}
const labels=[[0],[1],[2],[3]], domino=[[0,1],[2,3],[0,2],[1,3]];
function brute(P,D,J){
 const assigned=[];let res=0n;
 function dfs(i){
  if(i===P.length){res++;return;}
  const u=P[i];
  for(const C of D.has(u)?domino:labels){
   if(assigned.every((L,j)=>{
    const k=wt(u^P[j]);if(k>=3)return true;
    if(k===1&&(C.length===2||L.length===2))return false;
    return C.every(c=>L.every(l=>k===2?c!==l:((c===l)===J.has(key(u,P[j]))&&(c===l||wt(c^l)===2))));
   })){assigned.push(C);dfs(i+1);assigned.pop();}
  }
 }
 dfs(0);return res;
}
let tests=0;
function check(P,D,J){
 if(count(P,D,J)!==brute(P,D,J))throw Error(JSON.stringify([P,[...D],[...J]]));
 tests++;
}
function configs(n){
 for(let t=0;t<3**n;t++){
  let u=t, P=[],D=new Set();
  for(let i=0;i<n;i++,u=Math.floor(u/3)){if(u%3)P.push(i);if(u%3===2)D.add(i);}
  const E=pairs(P,1);
  for(let m=0;m<(1<<E.length);m++){
   const J=new Set(E.filter((_,i)=>m>>i&1).map(([x,y])=>key(x,y)));
   const all=E.filter(([x,y])=>J.has(key(x,y))).flat();
   if(new Set(all).size!==all.length)continue;
   check(P,D,J);
  }
 }
}
configs(4);
let seed=39;
function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>16;}
for(let r=0;r<500;r++){
 const P=Array.from({length:8},(_,i)=>i).filter(()=>rand()%4!==0);
 const D=new Set(P.filter(()=>rand()%5===0));
 const J=new Set(),occupied=new Set();
 for(const [x,y] of pairs(P,1))if(!occupied.has(x)&&!occupied.has(y)&&rand()%4===0){
  J.add(key(x,y));occupied.add(x);occupied.add(y);
 }
 check(P,D,J);
}
const rim=[3,6,12,24,17], wheel=[0,...rim], J=new Set();
check(wheel,new Set([0]),J);
if(count(wheel,new Set([0]),J)!==0n ||
   rim.some(x=>count(wheel.filter(y=>y!==x),new Set([0]),J)!==8n) ||
   count(wheel,new Set(),J)!==120n)throw Error('wheel counts');
console.log({tests,wheelSingle:120,properRimWithDouble:8});
```

This is a finite comparison model, not a cross-prime descent or an absolute-shtuka existence proof.
