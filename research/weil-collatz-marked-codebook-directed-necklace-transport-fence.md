# The marked mean-codebook has a directed necklace transport charge

2026-12-22. [Heraclitus's exact mean capacity](https://github.com/eliottcassidy2000/math/blob/cf6ad9f67939ed027b16f21425db1c51e088cb34/research/heraclitus-collatz-moving-range-exact-average-word-capacity-signed-rails.md) is attained by sliding windows, as [Riemann independently proved](https://github.com/eliottcassidy2000/math/blob/7f013e522ad269467fd93fab094866688a0dbc9a/research/riemann-collatz-overlapping-window-exact-mean-codebook-attainment.md). The new ingredient is that **keeping the two actual endpoint words imposes a directed transport bill**, even when the interior is allowed arbitrary overlap-compatible order. This is a necessary test for an actual accelerated Collatz orbit, not a descent proof. Principia's current [frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) retains coherent shell synchronization and the R115 packet contraction as open gates; this paper prices a marked finite segment, not either global gate.

## 1. Exact signed shell difference

Let L>=2. A positive integer tape has N distinct consecutive L-windows. Regard a word w as an edge xz -> zy, with vertices of length L-1, weight |w|=x+|z|+y. Write u,v for the actual initial and terminal vertices. Choose s with C=binom(s-1,L)<=N<=binom(s,L). All full shells of weight <s form a balanced edge set A; the cheapest unconstrained cost is W0=L binom(s,L+1)+s(N-C). (At s=L the base is empty.) If W is the tape's total window weight, then exactly

    E=W-W0 = sum_{w in A omitted}(s-|w|) + sum_{w selected, |w|>s}(|w|-s).

Direct each omitted low edge *backwards*, each selected high and shell edge forwards. The resulting multiset has out-in divergence 1_u-1_v, since A was balanced. For u != v it contains a directed path from u to v; any remaining cycles have nonnegative cost. Thus E is at least the shortest directed residual path cost. This avoids charging the same deviation to every overlapping window.

## 2. Exact relaxation metric

Complete a vertex a to the integer L-tuple a^+=(a,s-|a|), whose sum is s (allow negative last coordinate). Rotate the completed source (x,z,c_x) one place to (z,c_x,x). The completed target is (z,y,c_y). Their difference transfers |w|-s units **from the last to the penultimate slot**. For a high forward edge this is a nonnegative directed transfer; for an omitted low edge taken backwards the same direction and positive amount s-|w| apply, after aligning the source and target by rotation. A shell edge is free rotation. Thus along the residual path one can align rotations at every step and record only nonnegative transfers from i to i-1 on the circular L-slot board.

For two completed vectors a,b of equal sum the minimum directed transport cost, allowing rotations, is

    d(a,b)= min_{0<=j<L} [sum_i t_i - L min_i t_i],
    t_0=0, t_i=sum_{h=0}^{i-1}(rot_j(b)_h-a_h),  1<=i<L.

Proof: let f_i be the amount sent from i to i-1. Target-minus-source at i is f_(i+1)-f_i, so all possible flows are f_i=t_i+c. The least nonnegative choice is c=-min_i t_i, and the cost is their sum. This argument applies to negative formal completion coordinates as well, providing E>=d for every real tape. The minimization is only over cyclic rotations, not reflection, because orientation matters.

For positive completed endpoints the metric is exactly the shortest-path distance in the *unrestricted residual graph* (permit every low reverse edge, shell edge, and high forward edge). Every unit directed transfer between adjacent slots with donor>1 can be realized by rotating to put the donor last, then using one high edge of weight s+1, then rotating again. Zero-cost shell rotations are available at every positive completion. An optimal nonnegative flow has at least one zero arc. Cut there; schedule the remaining acyclic flows from upstream to downstream, since positivity of the final balances guarantees enough units at each donor after receipts. This yields a path of precisely d. The relaxation may reuse an edge and need not satisfy the prescribed total number of words; exact shortest path is not claimed to be exact tape optimum.

## 3. Endpoint residue and zero-cost rigidity

Define F(a)=sum_{i=1}^{L-1} i*a_i. For every edge xz->zy one has F(zy)-F(xz)=L*y-|w|. Consequently W is congruent to F(u)-F(v) mod L. A strengthened finite lower bound is

    W >= W0 + d + ((F(u)-F(v)-W0-d) mod L),

where mod returns 0..L-1. If the zero-cost situation is impossible, replace d by max(d,1) before rounding.

At E=0 all lower shells are present and only shell-s edges can be optional. The shell-s graph is disjoint directed rotation cycles: for each vertex a with |a|<=s-1 the successor appends s-|a|. Thus when u!=v they must be in the same cycle; the chosen shell edges consist of the unique proper directed u-to-v arc of length r0 and whole other cycles. When u=v, all selected shell edges form full cycles. For a cycle with period h its size divides L and L/h divides s. The exact number of cycles of length h is 1/h times the number of primitive positive length-h compositions of s*h/L (computed by ordinary divisor Möbius inversion). The optional counts are therefore a bounded subset-sum of these lengths. If the complete low shell graph is nonempty (s>L), it is connected: from any edge reduce its entries to ones by successive rotation and replacement. Every top cycle attaches to that base since at least one entry is >1. A partial arc must touch the base for an Euler trail to exist. For u=v the chosen endpoint must lie on the included graph. With these connectivity requirements the subset-sum condition is also sufficient by the Euler trail criterion.

The same proof of open overlap attainability extends Riemann's result to a **lower and upper sum strip** J<=weight<=K, with J>=L. If at least two full consecutive shells J,J+1 are present, the base is connected: rotate and replace to lower any excess to J; to redistribute units at weight J first increment a recipient, then decrement a donor, passing through J+1, with rotations positioning the edits. Every next-shell cycle attaches. Hence the cheapest N windows in that strip are one sliding tape whenever the full base has at least two different shell weights. This is an exact statement about the sum-strip relaxation, not a bound on the orbit's entire prefix discrepancy.

## 4. A finite fence at the same 1668 fixture

L=8, B=64/5, s=14. C=1287, W0=16016+14(N-1287); unmarked cap N=1668. For a closed tape, N=1668 has W0=21350 (mod 8 =6), while NB=21350.4: no closure. N=1667 is attained at zero excess: shell14 has 5 rotation cycles of length4 and 212 of length8, so choose 1 of length4 and 47 of length8 for 380 extra edges. Thus the exact closed unmarked capacity is 1667.

For marked u=(1,1,1,1,1,1,1), v=(2,2,2,2,2,2,1), the directed transport distance at s=14 is 15. F(u)=28, F(v)=49. At N=1668 the rounded deficit bound is 21 (cost at least 21371). Scanning N from1668 down, all N=1655..1668 fail the mean budget; N=1654 is the first not excluded (W0=21154, deficit >=17). This is a rigorous cap of 1654 **for these marks**, not a construction attaining that last number. In an actual distinct-state accelerated segment, use the exact two boundary words and observed mean valuation sum, replacing Heraclitus's unmarked capacity test with this sharper necessary inequality. The marked congruence then forces his exact height fence if the test fails. No assertion that every integer orbit visits such endpoint pairs, or that forced discrepancy implies descent.

## 5. Three distinct archive routes

- [Session40 marked square-sum ports displacement necklaces](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/session40_marked_ports_square_sum_20261023/audit-third/check_displacement_necklaces.py) reconstructed cyclic displacement from the marked permutation and distinguished converse from mere reversal. Here only rotation is free; transport is genuinely directed.
- [Strong-blue traversal games and torus line-graph winding](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/strong_blue_games_20261020f/README.md) separates vertex Hamilton paths from edge Euler words and preserves a named winding coordinate. Here the actual incidence divergence, not an unordered composition count, gives the residual path and its winding bill.
- [THM3337 AMM12592 cross-shell compression](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/01-canon/theorems/THM-3337-cross-shell-compression-attains-the-T4-floor.md) uses exact opposite defects of individually unbalanced shells. Our omitted and added shells likewise cancel only as a signed incidence ledger; taking their absolute total weight defects prices the residual direction.

## Independent finite replay

The following verifies the quotient metric by shortest paths on positive composition necklaces (118,716 ordered pairs across 1,092 quotient vertices), independent of the flow formula; it also checks the marked numerical cap. Run with node.

```js
function words(l,s){if(l===1)return s>=1?[[s]]:[];let out=[];for(let a=1;a<=s-l+1;a++)for(let w of words(l-1,s-a))out.push([a,...w]);return out}
function ro(a,j){return a.slice(j).concat(a.slice(0,j))}
function key(a){return ro(a,0).map((_,j)=>ro(a,j).join(',')).sort()[0]}
function dist(a,b){let n=a.length,best=Infinity;for(let j=0;j<n;j++){let z=0,f=[0];for(let i=0;i<n-1;i++){z+=b[(i+j)%n]-a[i];f.push(z)}let min=Math.min(...f);best=Math.min(best,f.reduce((t,v)=>t+v-min,0))}return best}
let tests=0,nodes=0;for(let l=2;l<=7;l++)for(let s=l;s<=l+7;s++){let W=new Map(words(l,s).map(w=>[key(w),w]));nodes+=W.size;let adj=new Map;for(let [k,w] of W){let e=[];for(let i=0;i<l;i++)if(w[i]>1){let v=w.slice();v[i]--;v[(i+l-1)%l]++;e.push(key(v))}adj.set(k,e)}for(let [k,a] of W){let q=[k],d=new Map([[k,0]]);for(let i=0;i<q.length;i++)for(let v of adj.get(q[i]))if(!d.has(v)){q.push(v);d.set(v,d.get(q[i])+1)}for(let [j,b] of W){if(dist(a,b)!==d.get(j))throw Error(JSON.stringify({l,s,a,b,pred:dist(a,b),got:d.get(j)}));tests++}}}
console.log({tests,nodes});let l=8,s=14,u=[1,1,1,1,1,1,1],v=[2,2,2,2,2,2,1],F=w=>w.reduce((a,x,i)=>a+(i+1)*x,0),D=dist([...u,s-7],[...v,s-13]);let caps=[];for(let N=1668;N>=1630;N--){let W=16016+14*(N-1287),e=D+((F(u)-F(v)-W-D)%l+l)%l;if(5*(W+e)<=64*N){caps.push({N,W,e,D});break}}console.log(caps);
```
