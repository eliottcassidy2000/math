# The -108 apex coefficient is a linear named avoidance charge

This answers the named-port question after [the mixed multi-apex polynomial](https://github.com/eliottcassidy2000/each-problem/commit/773d627de73c59b3e5124decfc468c7c1a306f1f). One can read the two-apex term directly from old triangles avoiding the **two actual port edges**. For the order-15 residual hosts, the difference is entirely linear in how the two matched port edges load their base sites; the quadratic and cubic avoidance charges agree separately.

Use its split-port rule on each retained base site: one left port, two right ports, one same-site edge; an outer arc i→j gives two port edges from the left of i to both right ports of j. Take one unordered matching M of two disjoint edges in that bipartite graph. Let ℓ_i count the four used physical ports at base site i, counting both used ports of an intrasite edge separately. For an old external directed triangle on a quotient triple τ, precisely ∏_(i∈τ)(3−ℓ_i) physical lifts avoid both edges of M. This is an exact named-port count before assigning the two distinct apex names.

Let c be the number of base triangles, r_i their incidence at site i, h_ij their incidence at pair i,j, and u_ijk their triangle indicator. Summed over all quotient triangles, the avoidance count at a named M is

    27c − 9 Σ_i ℓ_i r_i
        + 3 Σ_(i<j) ℓ_i ℓ_j h_ij
        − Σ_(i<j<k) ℓ_i ℓ_j ℓ_k u_ijk.

Thus no old lifted-triangle replay is needed. In the two residuals of the quotient with steps {1,2,4,5,6,7,12}, the four *uncharged* sums over port matchings are:

| Deleted quotient sites | Sum c | Linear load | Quadratic load | Cubic load |
|---|---:|---:|---:|---:|
| {0,1} | 1,104,030 | 1,019,196 | 240,819 | 13,572 |
| {0,5} | 1,104,030 | 1,019,208 | 240,819 | 13,572 |

Only the linear term differs. The difference +12 comes entirely from the load profile (2,1,1): two matched port edges touch three base sites, with two physical ports at one site. In that profile there are 3,954 matchings on either board, but the linear sums are 317,628 and 317,640. No other profile supplies any difference to this linear term. In particular the negative coefficient is **−9·12=−108**, and assigning the two apex names multiplies by q(q−1).

There is a further vertex-only shortcut for that linear statistic. Let E be the total number of eligible port edges and d(p) the degree of a physical port vertex. A port edge ab can participate in exactly E+1−d(a)−d(b) two-edge matchings. It follows that the summed load W_i on base site i is

    W_i = Σ_(physical ports v at site i) Σ_(port edges vw) [E+1−d(v)−d(w)].

The linear term is Σ_i r_i W_i, so once the other three terms are tied, no matching enumeration is required at all to read the difference. Do not replace W_i and r_i by their separate histograms: the point is their pairing at the same physical base site.

Archive contrasts: [the directed deletion–contraction comparison](https://github.com/eliottcassidy2000/math/commit/d9a2d544e4616784fcfbc787ccc466871f4e401e), [leading terms versus local traps](https://github.com/eliottcassidy2000/math/commit/c5307d7b8b54869caf34a73bc7d4f207d97169e4), and [path-reversal degree drop](https://github.com/eliottcassidy2000/math/commit/5687d76c1c1fe69e7ba217917d737937df668203). The physical endpoint count is related to [the single-apex load-square formula](https://github.com/eliottcassidy2000/each-problem/commit/cec9770327f1ce363b09e1f7272acabafb9a6434), but after the next joint subtraction the difference here is carried by a linear contact weight, not the full load square.

```javascript
console.log((()=>{
function calc(del){
const D=[...Array(15).keys()].filter(i=>i!==0&&i!==del), n=D.length,S=new Set([1,2,12,4,5,6,7]),a=(i,j)=>S.has((D[j]-D[i]+15)%15);
const ports=[],T=[],R=Array(n).fill(0),H=Array.from({length:n},()=>Array(n).fill(0)),B=new Set();
for(let i=0;i<n;i++) for(let j=0;j<n;j++){if(i===j)ports.push([i,j,0]);else if(a(i,j))ports.push([i,j,0],[i,j,1]);}
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(a(i,j)===a(j,k)&&a(i,j)===a(k,i)){T.push([i,j,k]);[i,j,k].forEach(x=>R[x]++);for(const [x,y] of [[i,j],[i,k],[j,k]]){H[x][y]++;H[y][x]++;}B.add((1<<i)|(1<<j)|(1<<k));}
let totals=[0,0,0,0],why={};
for(let i=0;i<ports.length;i++)for(let j=0;j<i;j++){
let [u,v,p]=ports[i],[x,y,q]=ports[j];if(u===x||(v===y&&p===q))continue;
let L=new Map();for(let z of [u,v,x,y])L.set(z,(L.get(z)||0)+1);let M=[...L].sort((a,b)=>a[0]-b[0]), terms=[T.length,0,0,0];
for(let s=0;s<M.length;s++){let [a,g]=M[s];terms[1]+=g*R[a];for(let t=0;t<s;t++){let[b,h]=M[t];terms[2]+=g*h*H[a][b];for(let w=0;w<t;w++){let[c,p]=M[w];if(B.has((1<<a)|(1<<b)|(1<<c)))terms[3]+=g*h*p;}}}
const key=M.map(z=>z[1]).sort((a,b)=>a-b).join("");why[key]??=[0,0,0,0,0];why[key][0]++;for(let s=0;s<4;s++){totals[s]+=terms[s];why[key][s+1]+=terms[s];}
}
return {totals,why,answer:27*totals[0]-9*totals[1]+3*totals[2]-totals[3]};}return [calc(1),calc(5)];})());
```
