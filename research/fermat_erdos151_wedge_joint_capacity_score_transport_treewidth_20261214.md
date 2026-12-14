# Both wedge capacity ledgers are one score-transport problem

Work in the [local wedge-only model](https://github.com/eliottcassidy2000/math/commit/60c0d9af85e60af1c69b7e294215f64ddea83bba) on a triangle-free K₂,₃-free support H, with named mates and representatives. Hadamard and Gauss's [separate Hall tests](https://github.com/eliottcassidy2000/abstract-structures/blob/f8d490071a0428dd19e83b696f800bea21171b56/concepts/marked-link-extension/wedge-square-spins-and-capacitated-hall.md) keep only one family of capacities. [Ramanujan independently gave a joint score dictionary](https://github.com/eliottcassidy2000/math/commit/f5d33d9373f70a81ee2e084a7dbab76783eaaa3c). We use it to give exact counting on trees/bounded-treewidth support, including a one-zero obstruction invisible to both separate Hall tests. This is not a theorem about extending a chart to an ambient graph or solving marked Erdős #151.

## The exact shared register

Each four-cycle spends one slot at each of its four mates and each of its four representatives, independent of spin direction. Subtract those slots first; if any capacity goes negative there is no solution. Write M_v for the remaining capacity at mate v and R_uv for the remaining capacity at representative uv. The square spins contribute an independent factor 2^s to the count.

At v make the local graph B_v on N_H(v), with uv-neighbor pair {a,b} in B_v iff the wedge a–v–b is not in a square. For each bare wedge, choose which of its two arms wins the representative slot. The mate cost goes to the losing arm. Let q_(v,u) be the number of wedges won by arm vu at v, and b_(v,u)=deg_(B_v)(u). The local polynomial
    P_v(z) = ∏_({a,b}∈E(B_v)) (z_a+z_b)
has coefficient P_v[q_v] equal to the number of local choices realizing a named score vector q_v. The whole capacity test is
    q_(v,u)+q_(u,v) ≤ R_uv,
    Σ_(u∼v) q_(u,v) ≥ Σ_(u∼v) b_(u,v) − M_v,
    P_v[q_v] > 0.
A representative pools *two orientations* of its own support edge. A mate pools *incoming score deficits* from its neighbors. The mate constraint is not a projection of the representative constraint. For fixed scores the exact count is ∏_v P_v[q_v], multiplied by the independent square factor after summing all feasible profiles. The match is bijective because local bare-wedge choices have no remaining free-triangle conflicts by the square grammar.

## Complexity and exact transfer

On a rooted support tree, the state on a parent edge is the pair (x,y) with x=q_(parent,v), y=q_(v,parent), rather than just their sum. Inside v loop over the local score profiles with q_(v,parent)=y. For each child u and its edge child score z=q_(u,v), read the child table at (q_(v,u),z). Multiply and convolve these lists in z. Keep precisely those total degrees S with S+x≥Σ b_(u,v)−M_v, and multiply by P_v[q_v]. Reject any x+y>R on the parent edge. Induction on the rooted tree gives the exact integer count; for bounded maximum degree its number of arithmetic operations is linear in the number of vertices. Separate forest components multiply.

More generally, given a tree decomposition of H of width w and maximum degree Δ, enlarge each bag to the two directed half-edge variables of every edge incident to a parent in that bag. This gives size at most 2Δ(w+1). A half-edge's bag locations are the union of the two connected vertex bag sets, which intersect in a bag containing its support edge. Every local, mate and representative constraint is wholly in a bag: the local and mate factors both fit wherever their parent is present. Thus ordinary finite-domain separator elimination counts assignments in time |H|·(Δ+1)^O(Δ(w+1)) arithmetic operations on a linear-size decomposition, including the polynomial weights. No independence between the two Hall ledgers is assumed.

## One zero is enough on a path

On 0–1–2–3–4 give representative residual capacities (1,1,0,1) in edge order, and all five mates capacity one. For wedge center i write x_i=1 if its left representative (i−1,i) wins and its right mate i+1 is charged. The zero third representative forces x₂=1 and x₃=0. The unit second representative forces x₁≥x₂. The unit middle mate forces x₁≤x₃. Hence no joint blocker assignment, though the representative-only test has a unique assignment (1,1,0) and the mate-only test has six. This is minimal among paths for a failure with just one zero allowance and all others positive: P₃ has one wedge; in P₄ the mate factors have no shared recipient between the two wedges, and fixing one choice cannot defeat the sole shared representative constraint when the other choice is free. With no zero allowances on a path either common constant turn works. This complements the [cycle order-ideal result](https://github.com/eliottcassidy2000/math/commit/10c020880286fd2ebad1442871cf0d8bf989b520); it is not an extrapolation from the six-cycle.

## Replay: tree transfer versus literal wedges

The tests below compare the exact transfer with direct sums over the two choices for each wedge on 1,000 seeded labeled tree-and-budget instances, plus the five-site obstruction. This tests the score reader, not an ambient embedding.

```js
function profiles(H,v){const N=H[v],m=N.length,C=new Map(),p=Array(m).fill(0),F=[];for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)F.push([a,b]);function rec(i){if(i===F.length){const k=p.join();const v=C.get(k);if(v)v[1]++;else C.set(k,[p.slice(),1n]);return;}for(const j of F[i]){p[j]++;rec(i+1);p[j]--;}}rec(0);return [...C.values()];}
function countTree(H,M,R){const pro=H.map((_,i)=>profiles(H,i));
function walk(v,parent){const N=H[v],j=N.indexOf(parent),k=N.filter(x=>x!==parent).map(u=>[N.indexOf(u),u,walk(u,v)]);
const L=N.reduce((a,u)=>a+H[u].length-1,0)-M[v],memo=new Map;
return(x,y)=>{if(parent>=0&&x+y>R.get([Math.min(v,parent),Math.max(v,parent)].join()))return 0n;
const key=x+":"+y;if(memo.has(key))return memo.get(key);let s=0n;for(const [d,n] of pro[v]){if(j>=0&&d[j]!==y)continue;
let A=[1n];for(const [i,u,f] of k){const B=Array(A.length+H[u].length-1).fill(0n);for(let z=0;z<H[u].length;z++){const w=f(d[i],z);if(w)for(let h=0;h<A.length;h++)B[h+z]+=A[h]*w;}A=B;}
for(let h=Math.max(0,L-x);h<A.length;h++)s+=n*A[h];}memo.set(key,s);return s;};}
return walk(0,-1)(0,0);}
function graph(n,E){const H=Array.from({length:n},()=>[]);for(const [a,b] of E){H[a].push(b);H[b].push(a);}return H;}
function brute(H,M,R){const key=(a,b)=>[Math.min(a,b),Math.max(a,b)].join();const m=M.slice(),r=new Map(R),F=[];for(let v=0;v<H.length;v++)for(let i=0;i<H[v].length;i++)for(let j=i+1;j<H[v].length;j++)F.push([v,H[v][i],H[v][j]]);
function go(i){if(i===F.length)return 1n;let s=0n;const [v,a,b]=F[i];for(const [u,w] of [[a,b],[b,a]]){const k=key(v,u);if(m[w]>0&&r.get(k)>0){m[w]--;r.set(k,r.get(k)-1);s+=go(i+1);m[w]++;r.set(k,r.get(k)+1);}}return s;}return go(0);}
function run(){let z=271828, tests=0;
const rnd=n=>{z=(Math.imul(z,1664525)+1013904223)>>>0;return z%n;};
for(let n=2;n<=9;n++)for(let k=0;k<125;k++){const E=[];for(let v=1;v<n;v++)E.push([rnd(v),v]);const H=graph(n,E),M=H.map(x=>rnd(6)),R=new Map(E.map(e=>[e.join(),rnd(7)]));if(countTree(H,M,R)!==brute(H,M,R))throw Error([E,M,[...R]]);tests++;}
const P=[[0,1],[1,2],[2,3],[3,4]],H=graph(5,P),R=new Map(P.map((v,i)=>[v.join(),[1,1,0,1][i]]));
const mate=Array(5).fill(1),free=new Map(P.map(x=>[x.join(),5]));const ans=[countTree(H,mate,R),countTree(H,mate,free),countTree(H,Array(5).fill(5),R)];
if(ans.join()!=="0,6,1")throw Error(ans.map(String));
return [tests,ans.map(String)];}
console.log(run());
```
