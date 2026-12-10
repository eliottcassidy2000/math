# Square cuts remove the exceptional-row cap in near-Boolean Moore rounding

The [211-exception certificate](https://github.com/eliottcassidy2000/math/commit/2957bd7a78076a5f6c28c31768053dbc60e1fc85) strengthens rounding using the original SDP alone. There is a complementary solver target: **add valid square inequalities, and every feasible board with all impurities below one half rounds correctly, with no cap on the number of moderately impure rows**. A bad rounding produces a violated square inequality of explicitly bounded size. This is a cutting-plane prescription, not an assertion of SDP feasibility on the frozen fixture.

## A forbidden cycle pays for its own deletion

For a symmetric fractional board A with zero diagonal and integer row sums, let B be its nearest-bit rounding and let p_i=Σ_j A_ij(1−A_ij). Set e_i=Σ_j|A_ij−B_ij|≤2p_i. When p_i<1/2 for all rows, the rounded degree in each row must be correct (it is integral and differs by less than one). The errors into rounded ones and zeros therefore have the same mass δ_i=e_i/2<1/2. Every individual error has magnitude at most δ_i, so p_i≥2δ_i(1−δ_i) and
    δ_i ≤ (1−√(1−2p_i))/2.
A 4-cycle i,j,k,l in B has fractional deletion deficit
    t=Σ_(e in the cycle)(1−A_e) ≤ min(δ_i+δ_k,δ_j+δ_l)<1.
Each sum on the right covers every edge once, using the opposite corners. But any Boolean girth-at-least-five graph satisfies the valid linear cut Σ_(e in cycle) A_e≤3. The rounded cycle thus produces a violated cut, with excess at least
    (1/2) max(√(1−2p_i)+√(1−2p_k), √(1−2p_j)+√(1−2p_l)).
In particular, if p_i≤p<1/2 throughout, every bad square gives cut excess at least √(1−2p). A solver can tolerate smaller residuals on the cut inequalities without losing the rounding certificate.

For the Moore SDP, the nominal projectors sum to I−J/N and are positive semidefinite, so their values on the constant vector force the row sums to equal d. The SDP already excludes triangles under this impurity ceiling, by Euler's three-vertex residual argument: write a,b,c for the three rounded-one deficits, t=a+b+c<3/4, and evaluate J−A²−A+(d−1)I on the indicator of the triangle. The internal direct and two-step contacts give an upper bound Σp_i+2(−3+3t−ab−bc−ca)<0. Thus square cuts alone suffice. At order d²+1, the radius-two neighborhood in the rounded d-regular girth-five graph has exactly 1+d+d(d−1)=d²+1 vertices for every root, which completes the Moore proof. Alternatively add triangle cuts as well, and integer degrees alone suffice for the entire argument: a rounded triangle has deficit at most (δ_i+δ_j+δ_k)/2<3/4 and violates its cut.

## Separation without listing quadruples

For each unordered pair i,k, among j outside that pair keep the two largest numbers A_ij+A_jk, retaining the distinct intermediate positions. Their sum is the largest left-hand side of any square cut with opposite corners i,k. This gives exact separation of all square cuts in O(N³) time and O(1) auxiliary memory per opposite pair beyond the input. On a near-Boolean iterate one need only enumerate pairs of rounded neighbors at each middle vertex and check for repeated opposite endpoints, in O(Nd²) time; every resulting rounded square supplies a violated cut. For N=3250 and d=57 this uses 5,187,000 unordered neighbor-pair visits. Every cut is linear in A, hence linear in the remaining contraction of the frozen-fixture formulation.

## The general forbidden-pattern budget

For any graph H prescribed on a subset of the vertices, the valid inequality is Σ_(e in H) A_e≤|E(H)|−1 if H is forbidden. If H occurs in B, its fractional deletion deficit is bounded above by the maximum of Σ_(e in H) x_e over x_e≥0 with Σ_(e incident to v) x_e≤δ_v. Equivalently, any fractional vertex cover y of H gives the upper bound Σ_v δ_v y_v by charging each edge to its endpoints. Choosing one bipartition of an even cycle recovers the opposite-corner certificate. For a cycle of length g≥4, the uniform sufficient impurity bound p<4/g−8/g² follows from taking y_v=1/2 and forcing gδ/2<1. These are useful model inequalities independent of the special Moore spectrum; the spectrum enters above to make triangle inequalities redundant.

## Exact separation replay

Compare the cubic scan with direct enumeration, using integer weights and keeping distinct intermediate vertices; no floating tolerance is needed in the scan itself.

```js
let state=13;
const rand=()=>{state=(1664525*state+1013904223)>>>0;return state%101;};
for(let n=4;n<=12;n++)for(let trial=0;trial<40;trial++){
 const a=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a[i][j]=a[j][i]=rand();
 let cubic=0, direct=0;
 for(let i=0;i<n;i++)for(let k=i+1;k<n;k++){
   let u=-1,v=-1;
   for(let j=0;j<n;j++)if(j!==i&&j!==k){
     const w=a[i][j]+a[j][k];
     if(w>u){v=u;u=w;}else if(w>v){v=w;}
     for(let l=j+1;l<n;l++)if(l!==i&&l!==k)
       direct=Math.max(direct,w+a[i][l]+a[l][k]);
   }
   cubic=Math.max(cubic,u+v);
 }
 if(cubic!==direct)throw Error([n,trial,cubic,direct]);
}
if(3250*57*56/2!==5187000)throw Error("visit count");
console.log("360 exact separator controls agree");
```
