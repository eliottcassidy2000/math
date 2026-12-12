# First-hit Ferrers clusters are intervals: a 1.4·10⁻⁹ explicit Darby capacity gap

2026-12-12. The uniform triangle-free edge retention capacity of Darby's whole actual Γ₁ is at most **28/43 − 1.4·10⁻⁹**. This does not solve #592, and the finite witness extracted by compactness has no size bound here. Builds on [the full nested host](https://github.com/eliottcassidy2000/math/commit/136c351343aca994ff83ebba6df88980eaa323ee), [the scalar Ferrers variance and wedge estimates](https://github.com/eliottcassidy2000/math/commit/9737ac6090c16840356ccbd9db2a9856729d000d), [Hadamard's first-hit edit idea](https://github.com/eliottcassidy2000/math/commit/d962e0a1bb0238ae01c6554adad495a259b44346), and [Littlewood's transport cancellation](https://github.com/eliottcassidy2000/math/commit/026f2ab459373b2ed171a0ebcabde7fe93fcbbe0).

## 1. First-hit clustering on an interval order needs no orientation repair

As in the scalar Ferrers estimate, let s=b−11q/18+1/6 be the ordinary pair kernel's supporting defect. Sort by its outdegree f, fill each row from the left, and truncate above the diagonal; call the result F₀(x,y)=1[y<f₀(x)] with f₀(x)=min(x,f(x)). Compression decreases b by at most s, and truncation removes mass at most 18s/7. Its symmetric complement U=1−F₀−F₀ᵀ has an interval neighborhood N_U(x) with **both endpoints nondecreasing** in x. Indeed for y≤x it requires y≥f₀(x), and for y≥x it requires f₀(y)≤x.

Assign each point to the first anchor in its U-neighborhood on an independent infinite uniform anchor list. A given anchor's full neighborhood is an interval. A higher-priority anchor of lower rank removes a prefix of it; one of higher rank removes a suffix. Thus each resulting first-hit class is itself an interval, not merely a measurable part. The resulting equivalence graphon, with singleton dust on never-hit points, keeps a natural order on its positive classes. After complementing we can orient directly by rank; no tournament on the classes has to be reconstructed.

## 2. The small error budget

Assume 0<s≤4·10⁻⁶ and take K∈{3,4} from the nearest scalar density endpoint. For U, the cited scalar estimates imply squared degree error from 1/K at most 9s+(72s)² and density P≤18s of ordered open wedges, with fixed nonedge endpoints. At most 578s vertex mass has U-degree <1/(2K). For a pair with at least one nonlow endpoint, the union of neighborhoods has mass ≥1/8. A U-nonedge is wrongly clustered precisely if the first hit in the union is in the intersection; a U-edge is wrongly split precisely if it is in the symmetric difference. Their integrated numerators are at most P and 2P respectively. Charge pairs with two low endpoints by their total mass, at most (578s)². Thus expected symmetric cluster edit is at most 24P+(578s)²<435s. Choose a successful anchor list. Infinite lists cause no issue: conditional on the pair, positive neighborhood-union measure has an almost surely finite first hit. The class assignment can be made measurable by choosing the first successful list among independent repetitions.

Let Δ≤435s be the edit distance. Size-biased L¹ error of cluster masses from 1/K is ξ≤3√s+507s by the variance and edge density estimates. The total mass of classes below 1/(2K), including dust, is ≤9300s: outside an exceptional set of mass at most 256(9s+(72s)²), the original U-degree is within 1/(4K) of 1/K; an erroneous small-class assignment then costs at least 1/(4K) in degree error, whose total is at most Δ. The number of remaining classes is exactly K because its difference from K is at most 4K²ξ<1. Each retained class has mass at least 1/K−2Kξ>1/6. Their total mass error is at most 6ξ. For these assertions: a small class contributes at least its mass divided by 2K to the size-biased error; a large class contributes at least its mass error divided by 2K; then improve the latter divisor to 6 once all large sizes exceed 1/6.

Attach the small residual gaps to neighboring large intervals. No large interval changes its ordering or is cut. The resulting unbalanced ordered interval kernel C differs from F₀ by at most Δ/2+9300s: the first symmetric edit is halved when both are oriented by rank, and filling gaps changes at most one ordered cell for each unordered pair touching the small vertex mass. Thus its outdegree differs from the sorted original f by ε₀≤9521s after the truncation is restored.

Undo compression **against the unbalanced C**. Its column costs (the distinct class outgoing degrees) are separated by at least 1/8. Changing the original column cost f to that of C costs at most ε₀ in the packing comparison, replacing the packed rows by C costs at most another ε₀, and subtracting a midpoint price for each row costs at most one more ε₀ in its budget discrepancy. Every mismatched entry pays at least 1/16. Hence the original kernel's distance to C is at most 16(s+3ε₀), still linear in s.

Only now rebalance: move the excess vertices to deficient classes without changing the class order. At most half the sum of absolute size errors is moved, and each changed endpoint costs ≤2 in directed L¹. The total balancing edit is ≤6ξ+9300s, so the entire estimate is
```
distance to a balanced ordered three/four kernel ≤ 18√s+470000s.
```
Above s=4·10⁻⁶ the RHS exceeds 1. At zero use rigidity or the vanishing-defect bounds. Rank construction and the preceding countable anchor selection allow the estimate to be applied conditionally on the spreadable array's global seed.

## 3. Numerical transfer

Apply the cited transport cancellation on the nested diagrams, before resetting the three/four mixing weights. If retention ρ is possible and the outer and inner approximation errors are η_o,η_i, it gives
```
ρ ≤ 226/349 + (241η_o+216η_i)/349.
```
At ρ=28/43−δ, mean defect in each ordinary cone is at most 43δ/18. Thus each mean approximation error is at most 18√((43/18)δ)+470000(43/18)δ. For δ=14/10¹⁰ use the rational square-root upper bound 58/10⁶. Inserting this contradicts the transfer inequality by exact arithmetic. The existing actual finite nested construction and spreadable reduction apply to this coverage threshold as well.

## Exact checks

The replay tests interval first-hit classes for all small triangular Ferrers shapes and every ordering of their anchors, and separately checks the numerical constants. It is not a substitute for the continuum interval argument.

```js
const ok=x=>{if(!x)throw Error("failed")};
let checks=0;
function perm(x){if(!x.length)return [[]];return x.flatMap((u,i)=>perm([...x.slice(0,i),...x.slice(i+1)]).map(y=>[u,...y]));}
for(let n=2;n<=6;n++){
 const p=perm(Array.from({length:n},(_,i)=>i));
 function go(f){
  if(f.length<n){for(let x=f.at(-1)??0;x<=f.length;x++)go([...f,x]);return;}
  const cmp=(a,b)=>Math.min(a,b)>=f[Math.max(a,b)];
  for(const a of p){
   const cls=Array.from({length:n},(_,i)=>a.find(x=>cmp(x,i)));
   for(let i=1;i<n;i++)if(cls[i]!==cls[i-1])ok(!cls.slice(0,i).includes(cls[i]));
   checks++;
  }
 }go([]);
}
ok(432+578**2*4e-6<435);
ok(64*(9+5184*4e-6)<578);
ok(256*(9+5184*4e-6)+16*435<9300);
ok(64*(3*.002+507*4e-6)<1);
ok(1/4-8*(3*.002+507*4e-6)>1/6);
ok(16*(1+3*9521)+12342<470000);
const dn=14n,dd=10n**10n,un=58n,ud=10n**6n;
ok(43n*dn*ud**2n<18n*dd*un**2n);
const etaN=18n*un*18n*dd+470000n*43n*dn*ud,etaD=ud*18n*dd;
ok(43n*349n*dn*etaD+43n*457n*etaN*dd<54n*dd*etaD);
console.log({checks,explicitGap:"1.4e-9"});
```
