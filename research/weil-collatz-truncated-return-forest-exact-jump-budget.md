# Exact jump-budget capacity of a partial functional graph, and Collatz short-return contraction

2026-12-22. [Hardy's physical high-excursion knapsack](https://github.com/eliottcassidy2000/math/blob/aff83c3f6b7ed362f821d514b517a56a75a827a4/research/hardy-collatz-exit-forest-truncated-excursion-joint-occupation-dual.md) treated every completed excursion as a fresh choice. [Littlewood independently found the short-return macroblock contraction](https://github.com/eliottcassidy2000/each-problem/blob/1dd0ce024c8db81f2d5f14ebedfe0e52ac5bc0a8/collatz/short-return-macroblocks-physical-occupation-dual.md) with a 32-state cutoff during this work. Our new theorem is **the exact longest distinct sequence of any partial function when an undefined step permits an arbitrary jump, under any fixed jump budget**. It gives a linear-time tree calculation and a monotone filtration of all return cutoffs. The independent replay covers 126,125 functional graphs and 747,486 graph/budget pairs. On the original 24-state trace budget the low cap is 115 (+) or 91 (-) at height 13,122, regardless of the valuation mean. No full Collatz termination is presumed.

## 1. Abstract exact theorem

Let V be finite, f:V -> V partial. A sequence of distinct vertices follows f whenever defined; at an undefined vertex it may stop or jump to any still unused vertex. The directed graph splits into rooted in-trees (root f undefined) and directed cycles with in-trees. For each undefined root i, define h_i as the largest number of vertices on a directed path ending there. Define g_i as the largest total vertex count of two disjoint directed paths in its component, the first ending at i, the second allowed empty and allowed to stop anywhere. Equivalently g_i is the maximum size of a rooted subtree with at most two leaves: if the paths are not connected, follow the second forward until the next edge hits the first and extend the second stopping just before the intersection. Conversely split a two-leaf rooted subtree at its branchpoint into disjoint paths, one ending at i. For a cycle component, let length c and let d be the greatest tree height at a cycle vertex including that vertex, counting only incoming off-cycle trees. Its longest distinct path has c+d-1 vertices. Let T be the maximum such quantity across cycle components, or zero.

Sort h_i descending, write H_r for the sum of the largest min(r,number of roots) heights, H_0=0, and H_r^(not i) for the analogous sum without i. Then for any integer r>=0 the exact maximum length using at most r undefined jumps is

    M_r = max( H_(r+1), H_r + T,
                 max_i [g_i + H_(r-1)^(not i)] if r>=1 ).

In the second term T=0 is harmless even if no cycle component. Proof: split a sequence at jumps. Every completed path before a jump must end at its component's undefined root, and distinctness permits at most one such completion per root. The terminal path either lies in an unused root component, in a cycle component, or in a root component already used by a completed path. These are exactly the three alternatives. Each upper bound is attainable in this relaxation by taking longest paths in distinct components, then a terminal longest path or the two-path witness at a repeated component. Arrange the completed path in that component before the terminal one and jump only between unused vertices. The path choice is unconstrained at undefined roots, not at any other vertex. Zero vertices can be treated separately.

For unrestricted jumps this simplifies to

    M = sum_i h_i + max(T, max_i(g_i-h_i), 0).

This is sharper than adding a free maximum terminal path to all root heights. On a simple chain of 30 vertices ending at its undefined root, no second disjoint branch exists, so M=30, not 60. For extension of the partial function by defining additional arrows, the whole admissible sequence set shrinks (a formerly arbitrary jump or stop now has one forced continuation or stop), hence M_r is nonincreasing for unrestricted jumps M. With the fixed number of **undefined** jumps, adding arrows can also make a previously charged jump free; no monotonicity for fixed r under graph extension is claimed.

## 2. Linear-time height and two-leaf computation

Strip indegree-zero vertices by a queue. At a vertex with children (off-cycle when on a cycle), let a1>=a2 be the largest two child heights, absent entries zero. Then

    h=1+a1,
    g=max(1+a1+a2, 1+max_child g_child),

where the second candidate is omitted for a leaf. Every two-leaf connected rooted subtree either branches at the current vertex or lives mostly under a single child. The queue accumulates h and g from already removed children, preserving two largest child heights and the best child g. Remaining vertices form cycles; sum cycle lengths and use their maximum off-cycle h. The unrestricted M calculation is O(|V|), and sorted prefix sums with one exclusion query per root give all needed jump-budget values (one budget O(q) after sorting q roots). Brute replay includes every partial function on 1..6 vertices and every jump budget 0..n-1; the exact formula agrees in all 747,486 cases.

## 3. Application to the signed accelerated map

Let U_b(x)=(3x+b)/2^v2(3x+b), b in {+1,-1}, and V the positive odd units modulo3 at most H. Starting at x in V, follow at most K successive high states (>H); if the next low state is reached after at most K high states define f_K(x) to be that low state, otherwise leave f_K(x) undefined. This is entirely finite. Intermediate states need not be retained in the quotient, because any actual sequence of distinct states has distinct low states, and its low sequence has precisely these compulsory short-return successors. If a completed transition from a low state uses an undefined f_K, its high excursion includes at least K+1 high states. If the orbit stops before returning, it has no further low state. Thus with N distinct endpoints of which h are high,

    N-h <= M_floor(h/(K+1)) <= M.

This uses the original physical high trace budget, without checking termination of any unresolved excursion. It ignores physical high-state collisions and valuation prices, so is an upper bound on actual low occupation, not a claimed exact full orbit length. If all returns happen to be defined the same computation gives a finite descent/cycle check for that low set, but no conclusion at larger H.

## 4. Exact finite fences

At H=13122,K=24, plus has 12 roots with total maximal rooted path count46 and terminal two-path extra at most5; known-cycle maximal path69. Minus has8 roots, sum21, extra0, known-cycle maximal path70. Thus M=115 and91. The maximal low prefix among closed components is the terminal bottleneck on both rails. For N=1000 force h>=885 or909, versus Hardy's 346/343 on the same trace horizon. At N=1668 force h>=1553 or1577, versus714/723. Smaller N use the actual jump budget, not just the total cap: for N=125, h>=40/48 (the unrestricted cap gives only10/34); at N=200 h>=100/113. At H=486,K=8 plus has one rooted height30, two-path bonus11, cycle maximum16, exact quotient cap46 rather than previous sum+free maximum60. This demonstrates the two-path correction even without increasing trace depth.

The following selected exact caps (computed with only K consecutive high states) illustrate the different scaling, not a uniform asymptotic law:

| H | K | plus unresolved roots | plus M | minus unresolved roots | minus M |
|--:|--:|--:|--:|--:|--:|
| 13122 | 24 | 12 | 115 | 8 | 91 |
| 13122 | 32 | 4 | 77 | 3 | 80 |
| 118098 | 48 | 17 | 143 | 22 | 185 |
| 354294 | 64 | 6 | 128 | 8 | 141 |
| 1062882 | 64 | 27 | 205 | 35 | 238 |
| 3188646 | 80 | 39 | 243 | 29 | 229 |
| 9565938 | 24 | 9278 | 27742 | 9373 | 28628 |
| 9565938 | 80 | 131 | 560 | 116 | 508 |

Independent forest proof [Riemann's two-sided ballot/CRT root bound](https://github.com/eliottcassidy2000/math/blob/7a08e3922d81b3d6c8ae3142edb64c4b9b34054f/research/riemann-collatz-exit-root-two-sided-ballot-crt-tail.md) supplies real short-root quotas but is limited to l+k below the physical CRT scale. Our exact jump-budget model isolates the remaining quantity: the heights and paired terminal branch lengths **in the contracted short-return forest**, rather than the lengths of original uninterrupted low runs. Controlling that contracted forest uniformly for growing H/K would be a new gate, not supplied by this computation. Principia's global synchronized-shell requirement remains open.

## 5. Three new historical mechanisms

- [S125 rooted forests and even-Fibonacci numeration](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/session125_rooted_forest_numeration_20261031/README.md): preserve the named attachment port and read direction; a singleton birth at an endpoint differs from the same birth at an interior vertex. Here repeated return remembers the actual low target rather than only an exit length.
- [S197 cyclic Gram kernels and rooted forest determinant](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/session197/path-polynomials/GRAM_FOREST_README.md): the physical kernel has exact named path-cover coordinates, not an adjacency-free product. Here two disjoint paths in the same basin must be counted as one retained fork.
- [Tame Frobenius arbitrary successor forest](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/research/frobenius-tame-transient-forest-exact-largest-order.md): descendant height is maximum over fork arms rather than their sum when the named parent is shared. Our one-path h uses maximum; the one reserved terminal path introduces the precise two-arm correction g-h. This is a combinatorial analogy, not a construction of absolute shtuka.

## 6. Reproduction

Node standalone. All low labels and counting integers are exact; step promotes to BigInt before any unsafe multiplication. Graph filtration stores first return within the largest requested K and then cuts arrows by the actual high duration. The direct literal corridor traversal at H=13122 also independently gave the stated root heights and longest terminal path. The following composes the all-graph/budget verifier and 112 finite boards through H=9,565,938 (96 boards through L12 and 16 more for L13,14).

```js
function step(x,b){if(typeof x==="bigint"){let y=3n*x+BigInt(b);while(!(y&1n))y>>=1n;return y<=BigInt(Number.MAX_SAFE_INTEGER)?Number(y):y}if(x>(Number.MAX_SAFE_INTEGER-1)/3)return step(BigInt(x),b);let y=3*x+b;while(y%2===0)y/=2;return y}
function cap(f){
 let n=f.length,deg=new Int32Array(n),h=new Int32Array(n).fill(1),s=new Int32Array(n),two=new Int32Array(n).fill(1),q=new Int32Array(n);let head=0,tail=0;
 for(let j of f)if(j>=0)deg[j]++;for(let i=0;i<n;i++)if(!deg[i])q[tail++]=i;
 for(;head<tail;head++){let i=q[head],j=f[i];two[i]=Math.max(two[i],h[i]+s[i]);if(j>=0){let d=h[i];if(d>=h[j]-1){s[j]=h[j]-1;h[j]=d+1}else s[j]=Math.max(s[j],d);two[j]=Math.max(two[j],two[i]+1);if(--deg[j]===0)q[tail++]=j}}
 let roots=0,sum=0,bonus=0,rootMax=0,cycMax=0,cycleCount=0,profile=[];
 for(let i=0;i<n;i++)if(f[i]<0){roots++;profile.push([h[i],two[i]-h[i]]);sum+=h[i];bonus=Math.max(bonus,two[i]-h[i]);rootMax=Math.max(rootMax,h[i])}
 for(let i=0;i<n;i++)if(deg[i]){let j=i,d=0,c=0;do{deg[j]=0;d=Math.max(d,h[j]);c++;j=f[j]}while(j!==i);cycMax=Math.max(cycMax,c+d-1);cycleCount++}
 return {roots,sum,bonus,cycMax,cycleCount,rootMax,profile,bound:sum+Math.max(bonus,cycMax)}
}
function returns(H,Kmax,b){
 let n=2*Math.floor(H/6)+(H%6>=1?1:0)+(H%6>=5?1:0),id=x=>2*Math.floor(x/6)+(x%6===5?1:0),num=i=>6*Math.floor(i/2)+(i%2?5:1),dest=new Int32Array(n).fill(-1),delay=new Int32Array(n),steps=0;
 for(let i=0;i<n;i++){let y=step(num(i),b),h=0;while(y>H&&h<Kmax){y=step(y,b);h++;steps++}delay[i]=y>H?Kmax+1:h;if(y<=H){let j=id(Number(y));if(j<0||j>=n||num(j)!==Number(y))throw Error("id");dest[i]=j}}
 return {dest,delay,steps}
}
function budget(B,r){let q=B.profile.slice().sort((a,b)=>b[0]-a[0]),n=q.length,p=[0];for(let [h] of q)p.push(p.at(-1)+h);let best=Math.max(p[Math.min(n,r+1)],p[Math.min(n,r)]+B.cycMax);if(r>0)for(let i=0;i<n;i++){let k=Math.min(n,r);let s=p[k]+(i>=k?q[i][0]-q[k-1][0]:0);best=Math.max(best,s+q[i][1])}return best}

let tests=0,graphs=0;for(let n=1;n<=6;n++){let f=new Int32Array(n);function gen(k){if(k<n){for(let i=-1;i<n;i++){f[k]=i;gen(k+1)}return}let exact=new Int32Array(n);function walk(i,mask,d,r){exact[r]=Math.max(exact[r],d);if(f[i]>=0){let j=f[i];if(!(mask>>j&1))walk(j,mask|1<<j,d+1,r)}else for(let j=0;j<n;j++)if(!(mask>>j&1))walk(j,mask|1<<j,d+1,r+1)}for(let i=0;i<n;i++)walk(i,1<<i,1,0);let B=cap(f),best=0;for(let r=0;r<n;r++){best=Math.max(best,exact[r]);if(budget(B,r)!==best)throw Error(JSON.stringify({f:[...f],r,best,pred:budget(B,r)}));tests++}graphs++}gen(0)}console.log({graphs,tests})
for(let b of [1,-1]){let R=returns(13122,24,b),B=cap(R.dest),res=[];for(let N of [50,75,100,125,150,200,500,1000,1668]){let h=0;for(;h<=N;h++)if(N-h<=budget(B,Math.floor(h/25)))break;res.push([N,h])}console.log({b,B,res})}
let rows=[];for(let L=5;L<=14;L++){let H=2*3**L;for(let b of [1,-1]){let Klist=L<=12?[8,16,24,32,48,64]:[24,48,64,80],R=returns(H,Klist.at(-1),b);for(let K of Klist){let f=R.dest.map((j,i)=>R.delay[i]<=K?j:-1),r=cap(f);rows.push({H,b,K,...r,steps:R.steps});}if(rows.at(-1).bound>rows.at(-Klist.length).bound)throw Error("monotone")}console.log(rows.filter(r=>r.H===H).map(({H,K,b,roots,sum,bonus,cycMax,bound})=>[H,b,K,roots,sum,bonus,cycMax,bound]))}
```
