# Endpoint flux of the mixed seven-orbit cores

**All orders:** there is an exact signed transport formula for gluing a Hamilton-path block as one uninterrupted run. It gives a necessary and sufficient local condition for a guaranteed product count with a fixed connector, and a two-connector repair when that condition fails.

**Finite-exact:** for all 288 normalized mixed seams between two rotating seven-banks the start/end flux is nonzero; its sign reads the majority direction. Up to tournament isomorphism there are 100 cores. The 62 bare Hamiltonian counts distinguish them up to converse, with 24 self-converse singleton fibers and 38 pairs. This concerns the bare 14-vertex cores, not all Chan–Pak witnesses.

## What to retain at the cut

For a tournament Y write s(y) and e(y) for the numbers of Hamilton paths of Y starting and ending at y, respectively, and H=H(Y). For any nonempty X with prescribed cross-arcs into Y, let L(x) count the Y-paths whose first vertex is beaten by x and E(x) those whose last vertex is beaten by x. Let C be the number of Hamilton paths of the joined board using Y in one uninterrupted run. For an X-path x₁,…,xₘ and a Y-path with first u and last v, the initial and final gaps contribute the conditions v→x₁ and xₘ→u. An interior gap after xᵢ requires xᵢ→u and v→xᵢ₊₁. Its count is L(xᵢ)−E(xᵢ₊₁) plus the number of Y-paths with u→xᵢ and xᵢ₊₁→v, by inclusion–exclusion. Summing telescopes exactly:

```
C = H(X) [H(Y) + Σ_{x,y : x→y}(s(y)−e(y))]
    + Σ_{X-path x} Σ_{Y-path u,…,v} Σ_{i<m} [u→x_i and x_{i+1}→v].
```

Deleting the Y-run recovers both paths and the uniquely chosen gap, so no multiplicities have been introduced.

* For every exterior X and every prescribed seam, C≥H(X)H(Y) if and only if s=e. Sufficiency follows from the nonnegative last term. Necessity follows by taking X to be a singleton that beats exactly the vertices with s(y)<e(y). The sharp worst singleton deficit is (1/2)Σ_y|s(y)−e(y)|.
* Even when s≠e, keep just the two candidate connectors M and its cross-arc complement. They retain all internal arcs and the same diagonal rotational symmetry, if the original connector had it. The signed terms cancel exactly across the two choices and each surplus is nonnegative. Thus at least one actual board achieves the product in the one-run sector. This is a two-choice construction, not a lower bound on both fixed seams, and not a theorem that the full Hamilton count ever falls below the product. The full count also allows split runs; compare the [odd-cycle-packing product](https://github.com/eliottcassidy2000/math/commit/25f38e1d05be68980ce2e3ba390482e7ece14672).

## Seven-orbit calculation

Use vertices A_i, B_i over Z/7 and orient A_i→B_j exactly when j−i belongs to the mixed seam S. Put k=|S|. Under the simultaneous rotation, s−e is constant on either bank; since its total sum is zero it equals δ on A and −δ on B. The exact endpoint dynamic program used below gives:

| k | normalized templates | interval for δ |
|---:|---:|---:|
| 1 | 16 | [−234537,−229703] |
| 2 | 48 | [−447591,−428351] |
| 3 | 80 | [−238055,−219601] |
| 4 | 80 | [219601,238055] |
| 5 | 48 | [428351,447591] |
| 6 | 16 | [229703,234537] |

The unmarked count H recovers min(k,7−k) by three disjoint ranges. Adding the *marked* sign δ then recovers k. It is not legitimate to fold the pair into an endpoint-balanced supervertex: its sharp deficit at a single fixed distinguishing spectator is 7|δ| in the one-run sector. For instance the first two prime two-orbit heights, 7·2158693 and 7·2163467, lose 3057257 and 3058993 one-run paths in their respective adverse attachments. Their total path counts remain subject to split-run corrections. The minimum-height converse pair (masks 112,50,1 and 112,50,63) has the same H=4698337 and opposite marked δ=±229703. That is a concrete negative control for using only the height to predict the response of a marked interface.

## Why the core classification is exhaustive

The 288 templates are Euler's reduction: simultaneous scaling leaves two possibilities for the first bank, the second retains all eight cyclic sign sets, and independent origins reduce the seam to eighteen nonconstant necklaces. To classify the resulting *unmarked tournament* up to isomorphism it suffices to use the normalizer of the displayed cyclic rotation. Its cyclic subgroup is Sylow: if a subgroup of order 49 contained it, its orbits on fourteen points would be exactly the two seven-banks and it would act by independent C7 rotations on them (each image has order at most seven, and the total action is faithful). That would force a uniform seam. Sylow conjugacy therefore lets any isomorphism be adjusted in the target to preserve the standard rotation subgroup.

Such an adjusted isomorphism consists of a common nonzero multiplier, two independent origins, and possibly swapping the banks. A swap takes the seam to the complement of its reflection. The replay takes the least mask tuple over exactly these operations. Converse inverts the arcs of all three masks. The normalized counts give 100 classes, 62 heights, 24 self-converse classes, and 38 doubletons, each a converse pair. Thus H classifies exactly up to converse in this family, while a labeled endpoint read can still split same-height transport.

### Scope and prior work

[Euler's 288 mixed seam replay](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524), [the five compact p/7p pairs](https://github.com/eliottcassidy2000/math/commit/d72bbf49b2292bc2b9bd80a458663aed708840de), [Fermat's all-order cutoff](https://github.com/eliottcassidy2000/math/blob/4a952c0e8805c69be9e06fd88e2e01cf83e78b82/research/fermat_chan_pak_five_cofactors_two_moving_orbits_all_order_20261213.md), and [Lagrange's prime-fiber isomorphism count](https://github.com/eliottcassidy2000/math/blob/f839694d32f3eaca0422ec0fc06a8f0cdc2aecef/research/chanpak_two_seven_orbit_classes_first_distinguishing_prime_20261213.md) supply the arithmetic background. The calculation here covers composite heights as well and reads directed endpoint flux rather than only exact total paths. It does not extend the current arithmetic cutoff by itself.

### Exact replay (JavaScript)

```js
const ms=Array.from({length:8},(_,i)=>[1,2,3].reduce((a,x,k)=>a|1<<((i>>k&1)?x:7-x),0));
const can=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);const hist={};let min=Infinity,max=0,t=[];
const c0=[14,42,3], c1=[22,22,3];
function masks(a,b,s){const A=Array(14).fill(0);for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=(j-i+7)%7;if(a>>d&1)A[i]|=1<<j;if(b>>d&1)A[i+7]|=1<<(j+7);if(s>>d&1)A[i]|=1<<(j+7);else A[j+7]|=1<<i;}return A}
function row(A){const n=A.length,Q=1<<n,D=new Int32Array(Q*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let m=1;m<Q;m++)for(let z=m;z;z&=z-1){const x=z&-z,i=31-Math.clz32(x),v=D[m*n+i];if(v)for(let w=(Q-1)^m,k=w&A[i];k;k&=k-1){const b=k&-k;D[(m|b)*n+31-Math.clz32(b)]+=v;}}
 return [...D.slice(-n)];}
function census(a,b,s){const A=masks(a,b,s),E=row(A),B=A.map((x,i)=>16383^x^(1<<i)),S=row(B);
 return {h:E.reduce((a,b)=>a+b,0),end:E[0],start:S[0],diff:S[0]-E[0]};}

const scale=(a,k)=>{let b=0;for(let d=0;d<7;d++) if(a>>d&1)b|=1<<((k*d)%7);return b};
function canonFull(a,b,s){let low=1<<22; for(let w=0;w<2;w++)for(let k=1;k<7;k++)for(let t=0;t<7;t++){
 let z=scale(w?(127^s):s,w?7-k:k); z=((z<<t)|(z>>(7-t)))&127;
 const x=scale(w?b:a,k),y=scale(w?a:b,k);
 low=Math.min(low,(x<<14)|(y<<7)|z);
}return low};
const buckets=Array.from({length:7},()=>[Infinity,0]); const counts={};const uniq=new Map();
for(const a of [0,3])for(const b of ms)for(let s=1;s<127;s++)if(can(s)){
 const a0=ms[a],k=canonFull(a0,b,s);if(uniq.has(k))continue;
 const v=census(a0,b,s),j=s.toString(2).replace(/0/g,"").length;
 uniq.set(k,[a0,b,s,v]);
 let y=buckets[j];y[0]=Math.min(y[0],v.h);y[1]=Math.max(y[1],v.h);
 const z=v.h+':'+Math.abs(v.diff); (counts[z]??=[]).push(k);
}
const mult=Object.values(counts).reduce((d,x)=>(d[x.length]=(d[x.length]??0)+1,d),{});
const first=Object.values(counts).find(x=>x.length>1)?.map(k=>uniq.get(k));
const cv=([a,b,s])=>canonFull(126^a,126^b,127^s); 
const cvFailures=Object.values(counts).filter(x=>x.length===2&&cv(uniq.get(x[0]))!==x[1]);
const self=[...uniq].filter(([k,v])=>cv(v)===k);
const hOnly=new Set([...uniq.values()].map(w=>w[3].h));
if(uniq.size!==100||hOnly.size!==62||Object.keys(counts).length!==62||
   mult[1]!==24||mult[2]!==38||cvFailures.length||self.length!==24)
 throw Error("converse classification");
const full=Array.from({length:7},()=>[0,Infinity,-Infinity,Infinity,0]); 
for(const a of [0,3])for(const b of ms)for(let s=1;s<127;s++)if(can(s)){
 const v=census(ms[a],b,s), k=s.toString(2).replace(/0/g,"").length;
 const f=full[k];f[0]++;
 f[1]=Math.min(f[1],v.diff);f[2]=Math.max(f[2],v.diff);
 f[3]=Math.min(f[3],v.h);f[4]=Math.max(f[4],v.h);
 if(Math.sign(v.diff)!==Math.sign(2*k-7))throw Error("wrong sign");
}
if(full.map(x=>x[0]).slice(1).join()!=="16,48,80,80,48,16"||
 full[1][4]>=full[2][3]||full[6][4]>=full[5][3]||
 Math.max(full[2][4],full[5][4])>=Math.min(full[3][3],full[4][3])||
 Math.max(full[1][4],full[6][4])>=Math.min(full[2][3],full[5][3]))
 throw Error("seam-weight check");
console.log({full, classes:uniq.size, heightValues:hOnly.size, mult, first});
```
