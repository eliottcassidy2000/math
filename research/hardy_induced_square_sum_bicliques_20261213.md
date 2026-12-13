# Induced square-sum rerooting bicliques: exact starts and sharp growth

Start with [Gauss’s rerooting card](https://github.com/eliottcassidy2000/abstract-structures/blob/76e05d5a93b3bf0b76cde1dc82d8de7cc9219971/abstract-concepts/gauss-deletion-flags-and-square-sum-component-ports.md), where the actual five-tiling move graph is K_(2,3), and [Littlewood’s divisor port card](https://github.com/eliottcassidy2000/abstract-structures/blob/19f0e014663db1e2a30fa42a29cb3ceca06311ca/abstract-concepts/square-sum-ports-and-extremal-divisor-budget.md), where an adjacent pair has many common neighbors. The new question puts the two mechanisms together: the two hubs must **not** be adjacent, and the leaves must have no mutual square-sum edges. Keeping only a common-neighbor count would not prove either condition.

Let M(N) be the maximum k for which the positive square-sum graph on 1,...,N contains an induced K_(2,k). Then
```
log M(N) = (log 2 + o(1)) log N / log log N.
```
Equivalently the least cap H(k) obeys log H(k) ~ (log k)(log log k)/log 2. This does not construct tournament rerooting fibers of every such type; it is an arithmetic realization theorem for their larger biclique analogues.

**Upper bound.** Each common neighbor c of a<b determines a factor pair of b−a through b−a=(v−u)(v+u), where a+c=u² and b+c=v². This is injective. The bound follows from the same [Wigert maximal divisor order](https://doi.org/10.4153/CMB-1983-078-5) used in [Littlewood’s proof](https://github.com/eliottcassidy2000/math/blob/d2c385ccc57a80d5bafafb4ec3deee9888d175be/research/littlewood_square_sum_ports_wigert_and_forest_compiler_bounds_20261213.md).

**Lower bound with all nonedges.** Let D be the product of the first r primes at least 5, let P be the largest, and w=ceil(sqrt(r)) log P. Retain all divisors f with sqrt(D)e^(−w) ≤ f ≤ sqrt(D). As in the adjacent-port proof, Chebyshev applied to the log of a uniform random divisor and the f↔D/f involution give at least 3·2^r/8 such divisors. Put d=9D, g=d/f, u_f=(g−f)/2, v_f=(g+f)/2. All are integral, u_f≥4sqrt(D), u_f decreases strictly with f, and u_f²≤(81/4)D exp(2w).

Instead of choosing a so the hubs are adjacent, let a range over the D integers 1,...,D. Put b=a+d and c_f=u_f²−a. These are distinct positive labels: b≤10D and c_f≥15D. Both required sums with c_f are squares for **every** a. The forbidden sums for inducedness are a+b=2a+d, and c_f+c_h=u_f²+u_h²−2a for f≠h. Each is affine injective in a with image in a real interval of length at most 2D. Such an interval contains at most 1+sqrt(2D) nonnegative squares; consecutive square-root indices give this bound regardless of where the interval starts. Thus the union of forbidden choices is O(4^r sqrt(D))=o(D), since log D~r log r. Some a avoids **all** spurious edges simultaneously. The chosen labels lie below (81/4)D exp(2w)+10D, whose log is (1+o(1))r log r. Taking r slightly below log N/log log N gives the lower bound for every sufficiently large N. Inverting the monotone bounds proves the assertion for H(k).

**Exact beginnings (finite replay).** For k=1 through 6 the sharp caps are 6, 46, 99, 274, 673, 1366. The k=2 and k=3 values agree with the known four-cycle and Gauss rerooting controls. At 1366, use hubs (3,483) and leaves (1,46,193,358,673,1366); deleting the last leaf retains the cap-673 optimum. The sweep visits each unordered nonadjacent hub pair and every independent subset of its common-neighbor list. A witness under the sweep cap and exclusion of all smaller choices give a global minimum for each reported k.
```js

const N=1600, A=Array.from({length:N+1},()=>[]);
const q=new Uint8Array(2*N+1);for(let i=1;i*i<=2*N;i++)q[i*i]=1;
for(let a=1;a<=N;a++)for(let s=Math.ceil(Math.sqrt(a+1));s*s<=a+N;s++){
 const b=s*s-a;if(b!==a)A[a].push(b);
}
const best=[0], witness=[null];let examined=0;
for(let a=1;a<N;a++)for(let b=a+1;b<=N;b++){
 if(q[a+b])continue;
 const C=A[a].filter(c=>c!==b&&q[b+c]);
 if(!C.length)continue;
 examined++;
 function go(start, chosen){
   for(let j=start;j<C.length;j++){
     const c=C[j];
     if(chosen.some(d=>q[c+d]))continue;
     const next=[...chosen,c],k=next.length,M=Math.max(b,c);
     if(best[k]===undefined||M<best[k]){best[k]=M;witness[k]=[a,b,...next];}
     go(j+1,next);
   }
 }
 go(0,[]);
}

if(best.join()!=="0,6,46,99,274,673,1366"||examined!==327875)
 throw Error("biclique census");
```
