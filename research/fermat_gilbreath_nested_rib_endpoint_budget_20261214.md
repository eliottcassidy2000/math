# Nested hot-rib cuts make a cumulative, endpoint-specific descent bound

**Proved:** deterministic bound for any nonnegative tape; portable to actual consecutive prime half-gaps. Finite census below; no proof of Gilbreath.

Start with [Euler's sibling budget](https://github.com/eliottcassidy2000/math/blob/755cf68f7ec813074a7fdd94e805545e9febfdf1/research/gilbreath_high_spine_sparse_budget_20261214.md), [Kaczynski's growing hot ribs](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md), [Erdős's local excision](https://github.com/eliottcassidy2000/math/blob/65b44eb8db9eb925ac12493a3b52c62600eb57fe/research/gilbreath_prime_run_near_cap_excision_20261214.md), [Weil's exact charged paths](https://github.com/eliottcassidy2000/math/blob/21a89b44234d7a7cfd6bbd9c045760f2930643d5/research/weil_gilbreath_saturated_spine_distance_and_rib_bypass_20261214.md), and [Hadamard's single exit toll](https://github.com/eliottcassidy2000/math/blob/b34fb2fa6a87ac10c5879498862220379fefddbc/research/gilbreath_marked_provenance_exit_toll_20261214.md). Compare the independent and more general [Parmenides matching of modular shell endpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/6bcb910f69179ee0cead13b8e50612eb8ccdb954/abstract-concepts/gilbreath-prime-rib-stacking-bipartite-toll-matching.md). The specialisation here uses exact endpoint-dependent tolls without any modular assumption, and sweeps actual prefix bounds. The additive step is: multiple exit constraints at different radii give a useful bound for a root above, or extending outside, all the protected windows. It does not infer that a spine from a prescribed root must travel through an arbitrary marked window.

Write h(a,b) for the absolute-difference cell on the inclusive subword [a,b], and g_j=h(j,j). A backward step drops one endpoint, chooses one parent and skips the other. When choosing the larger parent the increase in height is exactly the skipped sibling's height. If it chooses the smaller instead then the increase equals the skipped sibling height minus 2h(a,b). In particular a larger-parent path ending at j pays exactly g_j-h(A,B). This is Euler's identity, not a new local seam formula.

## Entry boundary, excluding two irrelevant tips

For l<j<r, require the target path to end inside the strict interval (l,r); the root starts outside its strict subtriangle. If the backward path first enters the strict subtriangle by dropping l, its previous interval is [l,b] with j<=b<=r-1 and its skipped sibling is [l,b-1]. If it enters by dropping r, the skipped sibling is [a+1,r] with l+1<=a<=j. Thus the cheapest *possible* charge for that endpoint is

    t_j(l,r) = min( min_{j-1<=u<=r-2} h(l,u), min_{l+2<=v<=j+1} h(v,r) ).

A uniformly valid, simpler toll t(l,r) is the minimum over the two ribs from depth 0 through depth r-l-2. Their final tips at depth r-l-1 cannot be the skipped sibling on the first entry. For radius 1 the toll is just the lesser of the two neighboring seeds; no first-row read is needed. If the strict interior gaps are multiples of m and the two exterior seeds have circular distances delta_L,delta_R>0 from mZ, the full rib minima are at least min(delta_L,delta_R), since every interior contact is a multiple of m. Hence the same arithmetic bound works as a certified (possibly smaller) toll even without constructing the local triangle.

## Additivity and finite-window certificate

Take strictly nested shells around j, meaning l_i is strictly increasing and r_i strictly decreasing in the list ordered outermost to innermost. If a root contains all shells, the path ending at j crosses each strict boundary. At most one boundary charge belongs to any step: every charged step deletes a single named coordinate, either l_i or r_i, and the left and right lists are distinct on their respective sides of j. Therefore h(A,B) <= g_j - sum_i t_j(l_i,r_i) for the actual larger-parent origin j. To eliminate the unknown origin, take the maximum of this residual over every j in [A,B], with independently chosen chains at each j (empty chain allowed). The bound remains valid with negative individual residuals clipped at zero. Overlapping shells are not automatically additive; a shared boundary coordinate could charge the same step twice.

A convenient reproducible specialization: for endpoint j use [j-r,j+r] at every admissible radius 1<=r<=16, and the uniform toll t. After filling only the first 30 difference rows, activate each charge when its right boundary enters the prime prefix. Keep the histogram of residual scores, so no deep difference-array cells are needed to obtain the bound. Unlike a census of isolated hot seams, this upper-bounds h(0,k) even when it sits far above the patches. Complementary idea for edge endpoints: for each a<j, the unique step deleting a skips [a,b-1] for some j<=b<=B, so min_{j<=b<=B}h(a,b-1) is a one-sided charge. Distinct a add. This becomes the exact route cost for j=B; symmetric cuts alone leave that endpoint completely uncharged. To mix certificates, use their maximum or explicitly require distinct charged coordinates.

## Actual consecutive primes

Use g_j=(p_(j+1)-p_j)/2 with p_0=3. First 40,000 gaps ending at 479,951: radius 1..16 improves the plain largest-gap upper bound on 39,968 prefixes. There are 33,635 named gaps with at least two positive charges in their available symmetric windows. Largest saving against the raw cap is 9, first attained at ending prime 370,423 (56 to 47), and the terminal prefix has the same 47 bound. At the gap (35,671,35,677), radii 1/2/3 contribute 26/1/3 on three distinct steps, excluding it as the dominant origin from any root containing those windows. The first 2,501 prefix bounds were also checked against the direct integer array.

Using the endpoint-specific minimum instead of the uniform one improves the final certified bound from 47 to **46**, a saving of 10 against the raw cap 56, first attained at 370,423. In the supplied replay change the inner depth loop lower limit from 0 to r-1: for a centered radius r, only depths r-1 through 2r-2 are reachable as skipped siblings on a path ending at j. This still beats the raw cap on 39,968 prefixes, and 34,765 starting gaps now have two positive charges. For instance, the 458,119-to-458,123 half-gap is 2 and the four radii 1/2/3/7 charge 25/1/18/11: it cannot be the origin for any root containing all four shells. The 2,501 direct comparisons pass in this version too.

A bound of 46 is nowhere near the desired 1. In particular, a terminal record half-gap can escape the symmetric certificate until a right collar arrives. The open question is not how many hot ribs exist, but whether every origin with enough height to make a wall defect must pay enough along its actual path. One-sided charges, longer or asymmetric nonduplicating shells, and the deep parity/height reserve are separate handles on that question. See [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712) for the deterministic obstructions and random-model result.

### Exact replay (JavaScript)
```js
function replay(n=40000,R=16,P=500000) {
const q=new Uint8Array(P+1);
for(let i=2;i*i<=P;i++) if(!q[i])for(let j=i*i;j<=P;j+=i)q[j]=1;
const p=[];for(let i=3;i<=P&&p.length<=n;i+=2)if(!q[i])p.push(i);
if(p.length!==n+1)throw "increase P";
const g=p.slice(1).map((x,i)=>(x-p[i])/2), d=[g];
for(let r=1;r<2*R-1;r++)d.push(d[r-1].slice(1).map((x,i)=>Math.abs(x-d[r-1][i])));
const act=g.map(()=>[]), f=g.map(()=>[]);let two=0,best=[0];
for(let j=1;j<n-1;j++){let b=0,pos=0;for(let r=1;r<=Math.min(j,n-1-j,R);r++){const l=j-r,h=j+r;let t=Infinity;for(let k=0;k<=2*r-2;k++)t=Math.min(t,d[k][l],d[k][h-k]);if(!t)continue;b+=t;pos++;act[h].push([j,b]);f[j].push([r,t]);}if(pos>=2)two++;if(b>best[0])best=[b,j,[p[j],p[j+1]],g[j],f[j]];}
const keys=new Uint32Array(Math.max(...g)+1), pen=new Uint32Array(n);let max=0,base=0,strict=0,maxdiff=0,wit=null,last;
const U=[];
for(let j=0;j<n;j++){base=Math.max(base,g[j]);keys[g[j]]++;max=Math.max(max,g[j]);for(const [i,b] of act[j]){keys[Math.max(0,g[i]-pen[i])]--;pen[i]=b;keys[Math.max(0,g[i]-pen[i])]++;}while(!keys[max])max--;U.push(max);const d=base-max;if(d){strict++;if(d>maxdiff){maxdiff=d;wit=[j,p[j+1],base,max];}}last=[p[j+1],base,max];}
const bin=g.slice(0,2501);let exactChecks=0;while(bin.length){const k=g.slice(0,2501).length-bin.length;if(bin[0]>U[k])throw "bound violation";exactChecks++;for(let j=0;j<bin.length-1;j++)bin[j]=Math.abs(bin[j+1]-bin[j]);bin.pop();}
return {n,R,two,best,strict,maxdiff,wit,last,exactChecks};
}
console.log(replay());
```
