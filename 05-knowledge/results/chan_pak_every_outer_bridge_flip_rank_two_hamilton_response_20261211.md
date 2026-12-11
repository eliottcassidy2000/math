# Every outer bridge flip is a Hamilton ascent, with an exact rank-two response
2026-12-11 · Nemenyi

[Heraclitus's one-flip theorem](https://github.com/eliottcassidy2000/math/commit/10770b74de806e0fa32eaf5382eb78ef13b72ae6) guarantees an improving bridge on every nonstrong tournament. In fact **every** arc from its first strong component to its last is strictly improving after reversal. The whole labeled table of Hamilton-path gains has rank at most two and is rank at most one if there are at least three components. All gains below also hold for their projected blue edges in the merged metagraph; different labeled flips need not yield different quotient neighbors.

[Hardy’s concurrent unmarked factorization](https://github.com/eliottcassidy2000/math/commit/d24f556dcf997832da5b44652d49642f240c2e92) independently obtained the average. The endpoint-marked factorization below refines it into the exact table, gives the cycle table, and gives lower bounds for **every** entry instead of the best entry.

## Color the two pieces of a path

Let C₁,…,Cₖ be the strong components in forward order, k≥2, and n≥3. Write H_i for the number of Hamilton paths in C_i, and H=∏H_i for the original count. Write S_U(x), F_U(x) for numbers of Hamilton paths in U starting or finishing at x. Take the unmarked empty path count to be one. Let
```
P(U)   = Σ_{A⊆U} H(A) H(U\A),
R_U(x) = Σ_{A⊆U, x∈A} S_A(x) H(U\A),
L_U(y) = Σ_{A⊆U, y∈A} F_A(y) H(U\A).
```
All subtournaments are induced; H(A) means their Hamilton-path count. Let B=∏_{1<i<k}P(C_i) and I=∏_{1<i<k}H_i. For a reversed outer bridge x→y (x∈C₁, y∈Cₖ), the exact change Δ(x,y) and new directed Hamilton-cycle count Γ(x,y) are
```
Δ(x,y) = B R_C₁(x) L_Cₖ(y) − 1_{k=2} F_C₁(x) S_Cₖ(y),
Γ(x,y) = I S_C₁(x) F_Cₖ(y).
```
Cycles are counted up to cyclic shift, not orientation reversal. These are products of endpoint vectors; the loss table in the first formula is the sole possible second rank-one term. For k≥3 the path and cycle tables are both positive rank one.

To prove the new-path term, split a new path across its unique backward arc y→x. Each side of that split, before and after the arc, visits components monotonically. In a component, the left and right subpaths (allowing emptiness) cover its vertex set and can be chosen independently of other components. Only the right subpath in C₁ must start at x and only the left subpath in Cₖ must finish at y. Concatenating yields the inverse bijection. The removed x→y cannot occur inside either side, since x and y are separated. Old paths lost to the flip must traverse the old components intact and in forward order; they use x→y only for k=2, with the indicated endpoint product. For the cycle count, cut at y→x and keep one intact path per component from x to y. The reversed bridge makes the tournament strong by closing the ordered chain (if k=2 some forward arc remains because n≥3).

## Pointwise gains without averaging

Every Hamilton path of U can be cut immediately before x; its suffix then starts at x and the prefix may be empty. This injection shows R_U(x)≥H(U). The analogous cut after y gives L_U(y)≥H(U). All |U|+1 cuts of every Hamilton path give distinct ordered two-path covers (recover the original path by concatenation), so P(U)≥(|U|+1)H(U).

If a vertex x has positive outdegree inside its component, then F_U(x)≤H(U)/2. Given a path finishing at x, remove x and insert it immediately before its earliest out-neighbor in the remaining order. The predecessor, if present, beats x by the choice of the earliest out-neighbor. Deleting x from the image and appending it recovers the original, so this injects paths finishing at x into paths not finishing there. By converse, S_U(y)≤H(U)/2 if y has positive indegree. Every nontrivial strong component provides both degrees, whereas for a singleton the endpoint fraction is one. These injections give uniformly:
```
k≥3:                      H_after/H ≥ 1 + ∏_{1<i<k} (|C_i|+1)
k=2, neither singleton:   H_after/H ≥ 7/4
k=2, one singleton:       H_after/H ≥ 3/2
```
In particular the ratio is at least 3 for every outer flip when k≥3. The two-component factors are lower bounds, not claimed sharp. If the input is transitive, every component is a singleton; the exact response to reversing its outer arc is 1+2^(n−2) Hamilton paths and one Hamilton cycle. The two-component average gain also has a closed form: [ (P(C₁)−H₁)(P(C₂)−H₂)−H ]/(n₁n₂), because each nonempty marked subpath has just one starting or finishing endpoint. For larger k multiply the numerator's endpoint product by B and omit the loss.

The component split comes from the archive's [five-term two-path-cover formula for vertex gluing](https://github.com/eliottcassidy2000/math/commit/88b91f2f86576317d45b79dc26cf1e9cf1ddfa2a) and [opposite chain insertions](https://github.com/eliottcassidy2000/math/commit/4a8b6d81eae44e182a86f8cd7e9a3a8b53bd455d). Here the backward arc forces two monotone pieces, so retaining both gives products instead of only an average. The rank formula concerns a local labeled response, not the rank of the adjacency or transition matrix of the metagraph; no exact Chan–Pak address or convergence of the Collatz map follows.

## Independent exact replay

Brute-force recurrence on induced subtournaments checks the gain, directed-cycle formula and pointwise lower bounds for all 1,438 outer flips from the 526 nonstrong inputs among all 1,096 labeled tournaments at orders 3–5. The cycle count is verified by enumerating independently from a fixed initial vertex.

~~~js
const replay = function(){
 let checks=0,nonstrong=0, flips=0;
 for(let n=3;n<=5;n++){
  const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);const full=(1<<n)-1;
  const endings=(A,s)=>{const a=Array(n).fill(0);if(!s)return a;for(let i=0;i<n;i++)if(s>>i&1){if(s===(1<<i))a[i]=1;else{const b=endings(A,s^(1<<i));for(let j=0;j<n;j++)if(A[j]>>i&1)a[i]+=b[j];}}return a;};
  const sum=a=>a.reduce((a,b)=>a+b,0), H=(A,s)=>s?sum(endings(A,s)):1;
  const con=A=>A.map((_,i)=>A.reduce((s,a,j)=>s|((a>>i&1)<<j),0));
  for(let code=0;code<2**E.length;code++){
   checks++;const A=Array(n).fill(0);E.forEach(([u,v],i)=>{if(code>>i&1)A[u]|=1<<v;else A[v]|=1<<u;});
   const R=A.map((a,i)=>a|1<<i);for(let j=0;j<n;j++)for(let i=0;i<n;i++)if(R[i]>>j&1)R[i]|=R[j];
   let remaining=full,L=[];while(remaining){const x=31-Math.clz32(remaining&(-remaining));let C=0;for(let j=0;j<n;j++)if((remaining>>j&1)&&(R[x]>>j&1)&&(R[j]>>x&1))C|=1<<j;L.push(C);remaining^=C;}
   if(L.length<2)continue;nonstrong++;
   L.sort((x,y)=> R[31-Math.clz32(x&(-x))]&y?-1:1);
   const V=con(A),left=L[0],right=L[L.length-1],h=H(A,full),idx=Array.from({length:n},(_,i)=>i);
   const subsets=s=>{let out=[];for(let t=s;;t=(t-1)&s){out.push(t);if(!t)return out;}};
   const internal=L.slice(1,-1).reduce((a,m)=>a*subsets(m).reduce((u,t)=>u+H(A,t)*H(A,m^t),0),1);
   for(const x of idx.filter(i=>left>>i&1))for(const y of idx.filter(i=>right>>i&1)){
    let p=subsets(left).filter(s=>s>>x&1).reduce((u,s)=>u+endings(V,s)[x]*H(A,left^s),0);
    let q=subsets(right).filter(s=>s>>y&1).reduce((u,s)=>u+endings(A,s)[y]*H(A,right^s),0);
    let lost=L.length===2?endings(A,left)[x]*endings(V,right)[y]:0;
    const B=A.slice();B[x]^=1<<y;B[y]^=1<<x;
    let after=H(B,full);
    if(after-h!==p*q*internal-lost||after<=h||after<(L.length>=3?2:((left&(left-1))&&(right&(right-1))?1.75:1.5))*h)throw Error([n,code,x,y]);
    const expectedCycles=endings(V,left)[x]*endings(A,right)[y]*L.slice(1,-1).reduce((a,m)=>a*H(A,m),1);
    const cycl=(current,remaining,start)=>!remaining?(B[current]>>start&1):idx.filter(v=>(remaining>>v&1)&&(B[current]>>v&1)).reduce((a,v)=>a+cycl(v,remaining^(1<<v),start),0);
    if(cycl(0,full^1,0)!==expectedCycles)throw Error("cycle");
    flips++;
   }
  }
 }
 return {checks,nonstrong,flips};
};
const r=replay();
if(r.checks!==1096||r.nonstrong!==526||r.flips!==1438)throw Error(JSON.stringify(r));
~~~
