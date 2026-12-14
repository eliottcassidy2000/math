# Nested wheel spans compose through one phase and a bounded slope bank

[Euler's disjoint-span inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/e5d02f95b85a0b811a1383e113fcaa9912981fb4/cards/marked-ray-escape/gilbreath-symbolic-wheel-inverse-disjoint-spans.md) retains each span's optimal margin as a function of radius. Exact spans can also be **nested**, as long as the intervals form a laminar family (any pair is disjoint, touches only at a prefix position, or one contains the other). This permits interleaved residual strips on either side of an interior child. The child needs one incoming wheel phase, not the parent's exact perturbation height. And instead of comparing all child line crossings, keep only the best intercept for each bounded slope.

## Laminar gluing at one fixed radius

Add the fixed total span as root. A node [l,r] contains its maximal children and an ordered chain of direct drivers not covered by children. Enforce its own net perturbation zero. Fix the missed residue vector globally and the comparison row. Given the incoming prefix phase eta at l, run the [four-interval chain state](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e756f00284332e3f672ea6adfce607aae5b766/cards/marked-ray-escape/gilbreath-wheel-chain-four-interval-state.md) only on its direct drivers. At a child insertion the current global phase is

    eta + (L_+ + L_−) modulo W.

Look up the child's best attainable margin or infeasibility at that phase. If feasible, add its margin to the carried score and leave the four direct-driver bounds unchanged. This is exact: the child runs at the same phase but has total perturbation zero, so it does not transport magnitude to the next direct driver. Only the residue of the incoming magnitude enters its wheel tests. At a direct driver, update its pair of bounds and check the situated full offset's residue. At the node's end, take the largest admissible direct plus total using conservation and add it to the child score. Retain only the largest accumulated score for each identical four-bound state. Compute the node's table for all W incoming phases; the root uses zero. Backtracking gives compatible integer moves. For example, the residual drivers may surround a nested interval, unlike the disjoint-block simplification.

## Magnitude-free inverse, with no arrangement of competing lines

Use top-phase radii k=Wq+W−1 and split q into [the physical saturation sectors](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810e7425ffdd94956eb7/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md) for all drivers. In a sector every residue is available and all four bounds of a node's direct-driver state have common slopes, independent of its chosen residue word. For each node, enumerate *possible direct-driver terminal states* first, ignoring wheel restrictions and children. The state bound is polynomial in the length and numerical W: lower bounds range over intervals of length O(rW), and upper width offsets have only O(r) choices per sign group. This superset is used only to collect events.

At a terminal state, the residue compatibility is constant. The direct group's four overlap inequalities give an integer activation cutoff. Its best direct value after activation is min(U_+,−L_−), whose two lines cross at most once. Split the sector at all these activation and switch points from all nodes. Use floors and ceilings to make integer cells, retaining equality consistently. These are **only local-state events**; do not collect crossings between competing child or parent envelopes.

On such a cell every local terminal value is a single affine expression or is inactive. Run the preceding tree DP symbolically. For each state retain a table mapping total slope to maximum intercept instead of a single accumulated scalar. At a child insertion combine its table with the current table by max-plus convolution; at a direct update keep the table, relabeling the four-bound state; and at a terminal update add the local affine line. A smaller intercept at equal slope never wins at any q in the cell and may be thrown out. The terminal slope of a node is nonnegative and at most W times the number of drivers in that node: the local slope is either W times a plus-group count or W times an unsaturated minus-group count, and each driver is counted in exactly one residual zone. All slopes are multiples of W. Thus there are at most **r+1 slopes** in every table, even if different nested choices generate exponentially many lines.

At the root, solve one affine inequality for each retained slope and take the earliest admissible integer in the cell. The first top-phase block and final radius phase follow as before. This is polynomial arithmetic work in r and numerical W, without depending on the driver magnitudes or enumerating all prefix phases. Crossing exact spans that are not laminar are not covered by the tree argument. The proof concerns admissible driver words, not the occurrence of periodic words on the true prime tape.

## Replay and archive sources

The fixed-radius DP passed 768 small nested instances against full integer enumeration, using both touching and strictly nested spans. The symbolic replay checks 330 radii across 160 sector instances against the fixed-radius DP. The local events exclude pairwise envelope intersections in the symbolic replay as in the theorem.

Archive draws: the [tropical Fibonacci transfer](https://github.com/eliottcassidy2000/math/blob/dd478486f681e60de05868839155e71e06cb6dc1/04-computation/tropical_cluster_dynamics.py) suggests adding weights along a continuation and maximizing over choices; the [circulant chi-per balance experiment](https://github.com/eliottcassidy2000/math/blob/e217c276d54b57e1c4ae43115dc53eb7b7d7f98b/04-computation/chi_per_sign_mechanism.py) warns that summaries must preserve the relative balance of the two groups; and the [Catalan/exponent-vector notebook](https://github.com/eliottcassidy2000/math/blob/cd2be2de34ac23d8435848b09ad6ff0871e46eb0/04-computation/what_numbers_are.py) motivates retaining a coefficient vector by degree rather than a list of the histories that produce it. Their other conjectural claims are not assumed.

```js
const mod=(n,W)=>(n%W+W)%W;
function structure(n,spans){
 let V=[...spans,[0,n]].sort((a,b)=>(a[1]-a[0])-(b[1]-b[0])).map(([l,r])=>({l,r,K:[]}));
 for(let i=0;i+1<V.length;i++){let v=V[i],w=V.slice(i+1).find(w=>w.l<=v.l&&v.r<=w.r);w.K.push(v);}
 let root=V.at(-1);
 function steps(v){
  v.K.sort((a,b)=>a.l-b.l);v.T=[];
  for(let i=v.l;i<v.r;){let w=v.K.find(w=>w.l===i);if(w){steps(w);v.T.push(w);i=w.r;}else v.T.push(i++);}
 }steps(root);return root;
}
function bestTree(d,s,W,m,k,spans){
 const R=structure(d.length,spans),h=[0];for(let x of d)h.push(h.at(-1)+2*x);
 const memo=new Map;
 function solve(v,a){
  if(mod(h[v.l]+2*a,W)===m)return -Infinity;
  const key=[v.l,v.r,a].join();
  if(memo.has(key))return memo.get(key);
  let tab=new Map([["0,0,0,0",0]]);
  for(const T of v.T){
   const out=new Map;
   const save=(x,b)=>{const code=x.join();if(b>(out.get(code)??-Infinity))out.set(code,b);};
   for(const [tuple,g] of tab){
    const z=tuple.split(",").map(Number);
    if(typeof T==='object'){
      const b=solve(T,mod(a+z[0]+z[2],W));if(b!==-Infinity)save(z,b+g);continue;
    }
    const lo=Math.max(-k,1-d[T]),j=s[T]>0?0:2;
    for(let t=0;t<W;t++){
     const L=lo+mod(t-lo,W),U=k-mod(k-t,W);if(L>U)continue;
     let x=z.slice();x[j]+=L;x[j+1]+=U;
     if(mod(h[T+1]+2*(a+x[0]+x[2]),W)!==m)save(x,g);
    }
   }tab=out;
  }
  let ans=-Infinity;
  for(const [key,g] of tab){
   const [L,U,M,V]=key.split(",").map(Number);
   if(mod(L+M,W))continue;
   const cap=Math.min(U,-M);if(cap>=Math.max(L,-V))ans=Math.max(ans,g+cap);
  }
  memo.set(key,ans);return ans;
 }
 return solve(R,0);
}
function brute(d,s,W,m,k,J){
 let n=d.length,x=[0],h=[0],best=-Infinity;
 for(let y of d)h.push(h.at(-1)+2*y);
 function go(i,p){
  if(i===n){if(x[n]===0&&J.every(([l,r])=>x[l]===x[r]))best=Math.max(best,p);return;}
  for(let z=Math.max(-k,1-d[i]);z<=k;z++){
   x[i+1]=x[i]+z;
   if(mod(h[i+1]+2*x[i+1],W)!==m)go(i+1,p+(s[i]>0?z:0));
  }
 }
 if(m!==0)go(0,0);return best;
}
let seed=1567,checked=0;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
const A=[[1,5],[2,4]],B=[[0,2],[2,6],[3,5]],C=[[0,3],[3,6],[4,6]],D=[[0,5],[1,4],[2,3]];
for(let i=0;i<768;i++){
 const d=Array.from({length:6},()=>1+rand(5)),s=d.map(()=>rand(2)?1:-1),k=rand(3),W=[3,5,7][rand(3)],m=rand(W),J=[A,B,C,D][rand(4)];
 if(bestTree(d,s,W,m,k,J)!==brute(d,s,W,m,k,J))throw Error(JSON.stringify({d,s,k,W,m,J}));checked++;
}
if(checked!==768)throw Error('fixed census');console.log(checked);
```

For the symbolic replay, keep the definitions through brute above and replace its final test loop by:
```js
function symbolic(d,s,W,m,q0,last,spans){
 const R=structure(d.length,spans),h=[0],events=new Set([0,last-q0+1]),baseK=W*q0+W-1;
 for(let x of d)h.push(h.at(-1)+2*x);
 const push=t=>{if(t>0&&t<=last-q0)events.add(t);};
 const add=(x,j,r)=>{
  const lo=Math.max(-baseK,1-d[j]),z=x.slice(),g=s[j]>0?0:2;
  z[g]+=lo+mod(r-lo,W);z[g+1]+=baseK-mod(baseK-r,W);return z;
 };
 function calc(v,x){
  const [L,U,M,V]=x,b=v.slope;
  if(mod(L+M,W))return null;
  let t=0;
  for(const [l,c] of [[L,b[0]],[-V,-b[3]]])for(const [u,a] of [[U,b[1]],[-M,-b[2]]])
   if(l>u)t=Math.max(t,a===c?Infinity:Math.ceil((l-u)/(a-c)));
  return {t,lines:[[b[1],U],[-b[2],-M]]};
 }
 function eventsAt(v){
  v.slope=[0,0,0,0];let S=new Set(["0,0,0,0"]);
  for(const T of v.T)if(typeof T==='object')eventsAt(T);else{
   const j=s[T]>0?0:2;v.slope[j+1]+=W;if(d[T]-1>baseK)v.slope[j]-=W;
   let Q=new Set;for(const x of S)for(let r=0;r<W;r++)Q.add(add(x.split(",").map(Number),T,r).join());S=Q;
  }
  for(const x of S){
   const d=calc(v,x.split(",").map(Number));
   if(!d)continue;push(d.t);
   const [[a,b],[c,e]]=d.lines;if(a!==c){let root=Math.floor((e-b)/(a-c));push(root);push(root+1);}
  }
 }
 eventsAt(R);
 const E=[...events].sort((a,b)=>a-b),ans=[];
 const merge=(where,a,b)=>{if(b>(where.get(a)??-Infinity))where.set(a,b);};
 for(let j=0;j+1<E.length;j++){
  const eta=E[j],end=E[j+1],mem=new Map;
  function go(v,phase){
   const key=[v.l,v.r,phase].join();if(mem.has(key))return mem.get(key);
   if(mod(h[v.l]+2*phase,W)===m)return new Map;
   let states=new Map([["0,0,0,0",new Map([[0,0]])]]);
   for(const T of v.T){
    let next=new Map;
    function save(z,a,b){let k=z.join(),R=next.get(k)||new Map;merge(R,a,b);next.set(k,R);}
    for(const [key,lines] of states){
     const z=key.split(",").map(Number);
     if(typeof T==='object'){
      const Y=go(T,mod(phase+z[0]+z[2],W));
      for(const [a,b] of lines)for(const [c,d] of Y)save(z,a+c,b+d);
     }else for(let r=0;r<W;r++){
      const x=add(z,T,r);
      if(mod(h[T+1]+2*(phase+x[0]+x[2]),W)!==m)for(const [a,b] of lines)save(x,a,b);
     }
    }
    states=next;
   }
   const ans=new Map;
   for(const [x,lines] of states){
    const info=calc(v,x.split(",").map(Number));if(!info||info.t>eta)continue;
    const [A,B]=info.lines, [c,e]=A[0]*eta+A[1]<=B[0]*eta+B[1]?A:B;
    for(const [a,b] of lines)merge(ans,a+c,b+e);
   }
   mem.set(key,ans);return ans;
  }
  const lines=go(R,0);
  for(let i=eta;i<end;i++){let b=-Infinity;for(const [a,c] of lines)b=Math.max(b,a*i+c);ans.push(b);}
 }
 return ans;
}
let seed=973,checked=0;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>15)%m);
for(let i=0;i<160;i++){
 const d=Array.from({length:5},()=>1+rand(22)),s=d.map(()=>rand(2)?1:-1),W=[3,5][rand(2)],m=rand(W),J=[[1,4],[2,4]];
 const start=rand(5),base=W*start+W-1,N=Math.min(6,...d.filter(x=>x-1>base).map(d=>Math.ceil((d-1-base)/W)));
 const z=symbolic(d,s,W,m,start,start+N-1,J);
 for(let j=0;j<N;j++){const b=bestTree(d,s,W,m,W*(start+j)+W-1,J);if(b!==z[j])throw Error(JSON.stringify({d,s,W,m,start,N,j,b,z}));checked++;}
}
if(checked!==330)throw Error('symbolic census');console.log(checked);
```
