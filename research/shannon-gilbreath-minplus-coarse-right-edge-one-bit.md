# Gilbreath: exact min-plus right-edge coarsening and a one-bit bottleneck certificate

**Finite exact theorem and replay, conditional on a row-cap envelope; not an infinite prime bound.** This extends [Hardy's parity matching](https://github.com/eliottcassidy2000/math/blob/9403cc330b8748bfc61eda9b7c56f5a9eea0f987/research/hardy-gilbreath-parity-matching-seam.md), [Fermat's aperture](https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md), and the sharp [146/151 replay](https://github.com/eliottcassidy2000/math/blob/9828de10f4cba8509585559588dd4059efb6f739/research/cauchy-gilbreath-million-right-edges-sharp-146-and-151.md).

## Exact layered tensor

Let x be the entering gap, d_i the old driver, y_0=x and y_(i+1)=|y_i-d_i|. At each depth retain only a set D_i of possible old values and a set Y_i of possible new values. The sets may be caps plus parity, named exact marks, or side information. Build one directed layered graph: edge y→z at depth i iff y∈Y_i, z∈Y_(i+1) and either y+z∈D_i or y≥z and y−z∈D_i. This is exact for independent per-depth allowed sets (the actual prime array is a subset). In particular it does not relax the equality into y+z≥d_i.

Forward reachability F_i and backward min-plus mass T_i(y) with terminal T_(n−1)(y)=y and

    T_i(y)=y+min_{y→z} T_(i+1)(z)

retain all possible suffix masses needed for the aperture. Infeasible suffixes have +∞. Every compatible tape has no overload within the truncated prefix iff for every reachable feasible y>1 at each layer i, T_i(y)≥2y−1. The universal lower bound for the next gap cap is 1+T_0(x). Thus the two conditions certify every smaller next gap provided deeper rows are binary. Proof: every feasible path is a compatible fold and every compatible fold is a path; the minimum over suffix paths is attained because the layer sets are finite. Forward reachability joins any allowed past to any allowed suffix at the named height. The test is necessary and sufficient for the truncated product-of-sets model, not necessarily for prime realizability.

## The critical edge

At the edge ending at prime 11116307 (j=733724 zero-based), x=15 and next gap=13. Use the per-row maxima across the first 2^20 exact appends as a common envelope for old and new. The sharp previous prefix-mass test required 151 entries and mass126; it read essentially every shallow magnitude. Instead use all old right-edge parities (equivalently the raw gap parity word by the triangular invertible Pascal matrix), the common envelope, and **one further Boolean mark: |15−d_0|≥3**. The actual first old gap is 18, hence this bit is true. No other old driver magnitude need be read. All 37 even d_0 choices except 14 and16 satisfy the exact min-plus no-overload test; these two fail, so the single Boolean mark is optimal in this independent-cap/parity model. Across the satisfying choices the guaranteed prefix mass is at least90, and the least overload margin is zero. It is smaller than the old exact mass126 but pays the actual moving driver budgets rather than charging a fixed worst-case requirement to a different completion.

With no mark the failure is attained by a compatible hypothetical fold beginning y=(15,1,73,0,0,1,1,0,1,0,0,1,...), old d=(16,74,73,0,1,2,1,1,1,0,1,2,...). The suffix after height73 can have mass71, one too little. This is **not** a consecutive-prime witness, merely optimality in the explicitly relaxed model. The required older parity data are still present; this does not claim one unrestricted raw bit suffices.

The same test on 144 selected edges (every 8192nd append after the window, or exact prefix slack ≤4) finds 73 with no extra exact old magnitudes at all; all pass with at most145 initial exact old values. This mixed result suggests adaptive *named* marks rather than a uniform deletion of all older magnitude data.

## Three older routes that actually transfer

- [Tropical tournament matrix atlas](https://github.com/eliottcassidy2000/math/blob/a85cdee935525096fc4e2d30311119b5bd4cd518/07-reflections/tournament-matrix-classic-results-atlas-codex-s210.md): min-plus products are exact transport of witness costs, here on a non-complete layered graph.
- [Zeckendorf–Ferrers marked split line cube](https://github.com/eliottcassidy2000/math/blob/a85cdee935525096fc4e2d30311119b5bd4cd518/research/eight-plane-zeckendorf-ferrers-marked-split-line-cube.md): keep scalar norm and the single named split decision. Here the cap and parity carrier retain the entire permitted fiber, and one named predicate removes just the dangerous branch.
- [Automorphism tower tagged transporters](https://github.com/eliottcassidy2000/math/blob/a85cdee935525096fc4e2d30311119b5bd4cd518/research/automorphism-tower-tagged-carry-exact-transporter.md): compare stages by a named boundary state; a stagewise abstract size is not enough to compose compatible paths. The exact forward/backward height seam is the analogous gluing interface, not an equivalence of towers and Collatz.

## Replay

The cap profile (each entry independently obtained by the sieve and fold scan) is:
```json
[77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62,61,61,61,60,59,59,58,58,57,57,57,57,56,56,56,56,56,56,55,54,54,53,52,52,51,50,50,50,49,48,47,46,46,44,44,43,43,43,42,42,42,40,39,38,38,38,38,37,37,36,36,35,35,34,34,34,34,33,33,33,33,32,32,32,31,31,31,30,30,29,29,27,27,27,27,26,26,25,24,24,24,23,22,20,20,19,19,18,17,17,17,15,15,15,15,15,14,14,14,14,14,14,14,13,13,12,12,11,11,11,11,8,8,8,8,6,5,5,5,5,5,4,4,3,3,3,3,2,2,1,1,1,1,1]
```
The old critical tape is:
```json
[18,12,11,8,7,6,3,3,3,2,1,0,1,0,0,0,0,1,1,1,0,0,0,0,0,1,1,1,1,1,0,0,1,0,1,1,0,1,1,0,0,1,0,0,1,1,0,1,1,1,0,0,0,1,1,0,1,1,1,1,0,0,1,0,0,1,1,0,0,0,0,0,0,0,1,1,0,0,1,1,0,1,0,0,0,1,0,0,1,1,0,0,0,0,0,1,0,1,0,0,0,1,0,1,1,0,0,0,1,0,1,0,1,1,0,1,1,0,0,0,0,1,0,1,0,1,0,1,0,1,0,0,1,0,0,0,0,5,0,4,0,3,0,3,0,0,1,1,0,1,1]
```
Exact DP, no numerical tolerance:
```js
function check(old,x,xnext,caps,keep=[],mode=0) {
 const n=old.length,B=Math.max(x,...caps),K=new Set(keep),inf=1e8;
 // old driver choices, and new parity known by recurrence
 const par=[x&1];for(let i=0;i<n-1;i++)par.push(par[i]^(old[i]&1));
 const allows=(i,d)=>K.has(i)?old[i]===d:d>=0&&d<=caps[i]&&((d^old[i])&1)===0;
 const valid=(i,y)=>y<=caps[i]&&(y&1)===par[i]&&(i>0||y===x);
 const next=(i,y,z)=>allows(i,y+z)||(y>=z&&allows(i,y-z));
 const F=Array.from({length:n},()=>new Uint8Array(B+1)),T=Array.from({length:n},()=>new Int32Array(B+1).fill(inf));
 F[0][x]=1;for(let i=0;i<n-1;i++)for(let y=par[i];y<=caps[i];y+=2)if(F[i][y])for(let z=par[i+1];z<=caps[i+1];z+=2)if(next(i,y,z))F[i+1][z]=1;
 for(let y=par[n-1];y<=caps[n-1];y+=2)T[n-1][y]=y;
 let bad=[],min=inf;
 for(let i=n-2;i>=0;i--)for(let y=par[i];y<=caps[i];y+=2)if(F[i][y]){let best=inf;for(let z=par[i+1];z<=caps[i+1];z+=2)if(next(i,y,z))best=Math.min(best,T[i+1][z]);T[i][y]=y+best;if(best<inf&&y>1){min=Math.min(min,best-y+1);if(best<y-1)bad.push([i,y,best]);}}
 if(caps[n-1]>1)for(let y=par[n-1];y<=caps[n-1];y+=2)if(F[n-1][y]&&y>1)bad.push([n-1,y,0]);
 return {ok:bad.length===0&&T[0][x]>=xnext-1&&T[0][x]<inf,mass:T[0][x],bad:bad.slice(0,10),min};
}
const old=[18,12,11,8,7,6,3,3,3,2,1,0,1,0,0,0,0,1,1,1,0,0,0,0,0,1,1,1,1,1,0,0,1,0,1,1,0,1,1,0,0,1,0,0,1,1,0,1,1,1,0,0,0,1,1,0,1,1,1,1,0,0,1,0,0,1,1,0,0,0,0,0,0,0,1,1,0,0,1,1,0,1,0,0,0,1,0,0,1,1,0,0,0,0,0,1,0,1,0,0,0,1,0,1,1,0,0,0,1,0,1,0,1,1,0,1,1,0,0,0,0,1,0,1,0,1,0,1,0,1,0,0,1,0,0,0,0,5,0,4,0,3,0,3,0,0,1,1,0,1,1];
const caps=[77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62,61,61,61,60,59,59,58,58,57,57,57,57,56,56,56,56,56,56,55,54,54,53,52,52,51,50,50,50,49,48,47,46,46,44,44,43,43,43,42,42,42,40,39,38,38,38,38,37,37,36,36,35,35,34,34,34,34,33,33,33,33,32,32,32,31,31,31,30,30,29,29,27,27,27,27,26,26,25,24,24,24,23,22,20,20,19,19,18,17,17,17,15,15,15,15,15,14,14,14,14,14,14,14,13,13,12,12,11,11,11,11,8,8,8,8,6,5,5,5,5,5,4,4,3,3,3,3,2,2,1,1,1,1,1];
let bad=[],lowest=Infinity;
for(let d=0;d<=caps[0];d+=2){
 const a=old.slice();a[0]=d;
 const r=check(a,15,13,caps,[0]);
 if(!r.ok)bad.push(d);
 else lowest=Math.min(lowest,r.mass);
}
if(bad.join()!=="14,16"||lowest!==90)throw Error("one-bit frontier");
const no=check(old,15,13,caps,[]);
if(no.ok||no.bad[0].join()!=="2,73,71")throw Error("zero-bit witness");
```
To independently obtain the cap profile and actual edge use Cauchy's sieve, width151 instead of600, storing max at each depth and the old edge at j=733724 before updating. Sample protocol uses same code selecting j≥151, j%8192=0 or prefix slack (sum−max(required overload mass,nextHalfGap−1))≤4. The final binary depth is146. The caps are finite empirical side information, not a proof of their renewal.

**Next:** use the exact graph to select sparse named cuts of the bad paths (instead of revealing contiguous prefixes), and derive a prime-specific moving cap profile with sufficient suffix mass.
