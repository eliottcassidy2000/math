# Exact pinned-tree loss at arbitrary capacities

This extends [Weil's prime-power budget recurrence](https://github.com/eliottcassidy2000/math/blob/e5beaa6881669dabd30437b5cce26c813b0a716b/research/weil-pinned-prime-power-tree-loss-budget-dp.md). Given any positive integer N, any supplied prime p, an n-vertex tree, and a nonnegative pinned lower count at each vertex, allocate total mass N with free surplus. An edge whose child-side mass is x charges v_p(binomial(N,x)). The exact minimum and a marked optimal allocation are computable in time polynomial in n and the bit lengths of N and p. In particular, N need not be a power of p and p need not divide N. This is a single-prime result with pinned lower counts; there is no result here for arbitrary incidence constraints or joint budgets across primes.

## Replace rounding by a two-borrow successor
Define S(N,M,k) as the least x with M≤x≤N and v_p(binomial(N,x))≤k, for 0≤M≤N. Let d be the number of base-p digits of N; pad M to d digits. Read the digits of x low to high and maintain (a,b,j): the current borrow for N−x, the current borrow for x−M, and the count j of borrows issued so far in N−x. Kummer's valuation is precisely the number of these outgoing borrows. For completeness, subtract using y_i=N_i−x_i−a_i+p a_(i+1) for y=N−x; summing unweighted digit equations gives s_p(x)+s_p(y)−s_p(N)=(p−1) times the number of outgoing borrows, since endpoints have zero borrow. Legendre's formula gives the valuation.

Fix incoming (a,b) and outgoing (a',b') at digit i. The allowable digits u of x are defined by
```
0 ≤ u < p
u+a>N_i iff a'=1
u<M_i+b iff b'=1
```
so form one interval. Use its leftmost element, taking j to j+a'. For each state keep the least numeric prefix; any continuation depends only on that state. Both final borrows must vanish. The least among terminal states j≤k gives S(N,M,k), simultaneously for every k. There are O(d²) arithmetic operations, with no loop over p digits and O(log N+log p)-bit arithmetic. For N=6,p=2 the exact one-edge loss row is (0,1,0,2,0,1,0): at budget zero the successor of 1 is 2, and the successor of 3 is 4. Prime-power divisibility rounding cannot describe this loss row.

## Tree gluing
Let B=d(n−1). The minimum mass D_v(b) for the subtree below v, excluding the parent edge from its budget, has the property that all larger masses up to N are realizable at no extra internal cost: put the surplus at v. For a child u, the least mass at total branch budget b, including the parent edge, is
```
H_u(b) = min_{0≤k≤min(d,b)} S(N,D_u(b−k),k).
```
An input mass larger than N is infeasible. Combine the child arrays by min-plus convolution and add the lower pin at v. At the root take the first budget with mass ≤N, and dump the remaining mass at the root. The recurrence is both a lower bound (use the budget split and actual cut masses from any witness) and constructive (add every successor's rounding surplus at its child root). It takes O(n B²+n B d²) arithmetic operations: evaluate all k together for each distinct D_u entry, then take the branch minima. The backpointers recover the same marked cuts, not just the optimum value. Edge-specific admissible budgets also work by excluding inadmissible digit counts in the successor state; a bank of different primes on different edges works when each edge charges just its own prime.

## Replay
141,163 digit-successor cases checked against direct factorial valuations, and 1,800 pinned trees against exhaustive distributions. The replay uses small integer cases including capacities that are not prime powers.
```js
function digits(n,p,d=0){
 const a=[];do{a.push(n%p);n=Math.floor(n/p)}while(n||a.length<d);return a;
}
function succ(N,M,p) {
 const ns=digits(N,p), ms=digits(M,p,ns.length), d=ns.length;
 let R=Array.from({length:d+1},()=>[Infinity,Infinity,Infinity,Infinity]);R[0][0]=0;
 let w=1;
 for(let i=0;i<d;i++,w*=p){
  const U=Array.from({length:d+1},()=>[Infinity,Infinity,Infinity,Infinity]);
  for(let v=0;v<=i;v++)for(let a=0;a<=1;a++)for(let b=0;b<=1;b++){
   const old=R[v][2*a+b];if(!Number.isFinite(old))continue;
   for(let aa=0;aa<=1;aa++)for(let bb=0;bb<=1;bb++){
    let lo=0,hi=p-1;
    if(aa)lo=Math.max(lo,ns[i]-a+1);else hi=Math.min(hi,ns[i]-a);
    if(bb)hi=Math.min(hi,ms[i]+b-1);else lo=Math.max(lo,ms[i]+b);
    if(lo<=hi)U[v+aa][2*aa+bb]=Math.min(U[v+aa][2*aa+bb],old+w*lo);
   }
  }
  R=U;
 }
 let lo=Infinity;return R.map(T=>lo=Math.min(lo,T[0]));
}
function tree(N,p,parent,mark){
 const n=parent.length,d=digits(N,p).length,B=d*(n-1),A=[];
 const h=new Map();
 for(let v=n-1;v>=0;v--){
  let T=Array(B+1).fill(mark[v]);
  for(let u=v+1;u<n;u++)if(parent[u]===v){
   const H=A[u].map((_,b)=>{
    let z=Infinity;
    for(let k=0;k<=Math.min(b,d);k++){
     const x=A[u][b-k];if(x>N)continue;
     if(!h.has(x))h.set(x,succ(N,x,p));
     z=Math.min(z,h.get(x)[k]);
    }return z;
   });
   T=T.map((_,b)=>{let z=Infinity;for(let j=0;j<=b;j++)z=Math.min(z,T[b-j]+H[j]);return z});
  }A[v]=T;
 }return A[0].findIndex(x=>x<=N);
}
function val(N,x,p){
 let v=0,y=N-x;while(N){N=Math.floor(N/p);x=Math.floor(x/p);y=Math.floor(y/p);v+=N-x-y}return v;
}
function audit(){
 let c=0,b=0;
 const P=[2,3,5,7,11,127,1009];
 for(const p of P)for(let N=1;N<=100;N++)for(let M=0;M<=N;M++){
  const x=succ(N,M,p);
  for(let k=0;k<x.length;k++){let a=M;while(val(N,a,p)>k)a++;
   if(x[k]!==a)throw Error([N,M,p,k,x[k],a]);c++;}
 }
 let seed=739;
 function rand(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m;}
 for(let j=0;j<1800;j++){
  const n=1+rand(6),N=1+rand(13),p=P[rand(P.length)];
  const parent=[-1];for(let v=1;v<n;v++)parent.push(rand(v));
  const mark=Array(n).fill(0),mass=1+rand(N);
  for(let u=0;u<mass;u++)mark[rand(n)]++;
  const z=mark.slice();let best=Infinity;
  function dfs(u,left){
   if(u===n-1){
    z[u]+=left;const S=z.slice();let v=0;
    for(let i=n-1;i>0;i--){v+=val(N,S[i],p);S[parent[i]]+=S[i];}
    z[u]-=left;best=Math.min(best,v);return;
   }
   for(let a=0;a<=left;a++){z[u]+=a;dfs(u+1,left-a);z[u]-=a;}
  }
  dfs(0,N-mass);
  if(tree(N,p,parent,mark)!==best)throw Error([N,p,parent,mark,best]);
  b++;
 }
 return [c,b];
}
console.log(audit());
```
