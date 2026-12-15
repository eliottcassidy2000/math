# The exact split-chart degree debt, and the later-stage head carry tax

Two different comparison costs occur in the actual [nullFiltration recursion](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Integration/Vanishing.lean#L135-L163). Both calculations below keep the same named polynomial across the labeled branches. Neither changes the actual signed Witt addition.

## 1. Exact two-axis LCM criterion for the split first stage

Use the split linear coordinates and [Hadamard's two-budget region](https://github.com/eliottcassidy2000/math/blob/053a2235ec622cfe39fee6f4493301a9b5d74258/research/project11-split-witt-exact-two-degree-budgets.md). Let D be relation slots and Y free slots, and let V_f be the projection of the full head factor U_f at D=0. For any nonzero projected output H, branch f must have V_f≠0, H divisible by V_f, and
```
deg(H/V_f) ≤ κ_f := min(k, 2k−deg U_f, k−deg_Y U_f).
```
Both inequalities are **necessary**, including when projection drops surviving degree. Indeed write G=U_f B_f+R_f. The output and the correction both have surviving degree ≤k and total degree ≤2k. Hence so does U_f B_f. Both degrees add under multiplication in a polynomial ring (for the Y-degree view the coefficients as lying in the relation-variable domain). Projection onto D=0 cannot increase either degree of B_f. For the projected B_f the two degrees coincide. Thus the required quotient satisfies precisely the displayed bounds.

Conversely if H obeys the two source output cuts and all these conditions, choose each B_f=H/V_f separately on the free side. Then (U_f−V_f)B_f puts positive D-weight at least one in every monomial by the source head-power formula. Its total degree is ≤2k and Y-degree ≤k by construction. It belongs to the relation-product region. Subtract it, proving the original memberships for the **same** H.

This characterizes the entire projected first-stage output, not merely its evaluation. On the free head polynomial menu use the ordinary LCM L of the V_f. The factors are in the free head subring; every higher-digit sector is a monomial times an ordinary head polynomial. Any nonzero evaluation requires such a sector, hence requires L to pass both cuts and each κ_f. Conversely L itself works when these conditions hold, and its value detects whether all projected outputs vanish. Resetting a sector address to 1 only weakens both nonnegative upper cuts. If a V_f is zero the whole projected output is zero. No degree-preservation assumption on projection is needed. The exact joint signature is (deg U_f, deg_Y U_f, deg V_f) on each original named branch, together with both cuts on L. This strengthens the sufficient test in the two-budget note to necessity and answers the hidden degree issue in the split-linear example.

## 2. All-stage depth-one comparison in the relation-free one-variable case

Assume no relation slots. Keep m free variables, source multiplier cap k, and any list of head factors U_{j,f}. Let δ=p^(n−1), and T_i=X_(i,0)^δ. Each high-depth polynomial has a unique direct sum by addresses: exponent residues r_i in [0,δ) of the lowest slots, and literal exponents in every other digit. Extracting an address leaves a polynomial in the T_i. The grading is by (Z/δ)^m times the free nonnegative lattice of the other digits. Cuts, intersections, sums, and products in the recursion respect it because the factors are at address zero.

The ordinary depth-one recursion with its original cap embeds in the higher-depth recursion by the T_i substitution. Conversely, address extraction sends the higher-depth null space at every stage into the ordinary recursion with its **multiplier cap only** enlarged to k+m−1. The original two upper cuts on the fresh output remain unchanged. Induct on the stage. For a product of a sector term from the old stage and a multiplier sector term, contraction gives the product of their head polynomials multiplied by a head monomial consisting of one carry at each coordinate with r_i+s_i≥δ. If no carry occurs, the extracted multiplier has degree ≤k. If a carry occurs, its original address has positive weight, and the extracted multiplier has integral head degree ≤k−1. There are at most m carries, so absorb all of them in that multiplier polynomial and use induction on the old-stage factor. Factor-only products do not carry because their factors are at address zero. Sum the terms from each branch before applying the intersection, so the contraction of a fresh polynomial remains the same in every branch. Also the original upper cuts weaken under removing a nonnegative-weight address. This proves the induction.

When m=1 the two multiplier caps coincide. The depth-one recursion therefore decides the source's scalar vanishing at **every stage and every Witt depth** in the relation-free one-variable case: a high-depth output is a sum of its address monomials times extracted head polynomials, and each head polynomial evaluates on the same ordinary residue as the depth-one chart. The converse follows from the embedding. No previous-stage term is silently dropped.

In more variables there is a real obstruction to the naive contraction proof. At δ=3 and k=2 take old lowest-slot residues (2,2) and multiplier residues (1,1) with an extra head factor T₁. Both input weights are ≤2, but putting both carries into the contracted multiplier yields T₁²T₂ of degree three. This disproves the undebited product estimate, not depth-independence of the full multivariable recursion. At arbitrary m, if the enlarged depth-one stage already vanishes, the higher-depth stage does too. Neither this sandwich nor the exact split first-stage result covers nonlinear supplied relations together with old terms.

Finite replay for the first statement: 3,072 full-factor/degree cases, using direct enumeration of bounded witnesses against the exact projected possible outputs. No Lean run.
```js
const deg=(P,q)=>P.reduce((a,[x,y])=>Math.max(a,q?x:x+y),-Infinity);
function mons(k){let out=[];for(let x=0;x<=k;x++)for(let y=0;x+y<=k;y++)out.push([x,y]);return out;}
const add=(...ps)=>{let s=new Set;for(const a of ps)for(const m of a){let k=m.join();if(s.has(k))s.delete(k);else s.add(k);}return [...s].map(x=>x.split(',').map(Number));};
const mul=(a,b)=>add(...a.map(([x,y])=>b.map(([u,v])=>[x+u,y+v])));
const masks=a=>Array.from({length:1<<a.length},(_,m)=>a.filter((_,j)=>m>>j&1));
const rep=a=>a.map(e=>e[0]).sort((x,y)=>x-y).join();
let tests=0;
for(let k=1;k<=3;k++)for(const U of masks(mons(3))){
 const M=masks(mons(k)), barU=U.filter(e=>!e[1]), actual=new Set(), formula=new Set();
 for(const B of M){
  const C=mul(U,B);
  if(C.some(([x,y])=>y===0?x>k:x>k||x+y>2*k))continue;
  actual.add(rep(C.filter(e=>!e[1])));
 }
 const cap=Math.min(k,2*k-deg(U,false),k-deg(U,true));
 for(const B of masks(mons(k).filter(e=>e[1]===0)))if(deg(B,false)<=cap){
  const G=mul(barU,B);if(deg(G,false)<=k)formula.add(rep(G));
 }
 if(actual.size!==formula.size||[...actual].some(x=>!formula.has(x)))throw Error([k,U,[...actual],[...formula]]);
 tests++;
}console.log(tests);
```
