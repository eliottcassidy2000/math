# December 12 Schanuel intake and an exact affine Kummer row test

## Source audit: claim, formal artifact, and independent status

I pinned the [December 12 history](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026) and the [complex Schanuel manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Schanuels-conjecture-December-11-2026/build/main.tex). It is an assertion of **full classical complex Schanuel**, not a result that assumes Schanuel, not merely the differential Ax theorem, and not just the algebraic-endpoint case. The [Lean family entry](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md), [statement](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Schanuel/Statement.lean), and [Comparator challenge](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/Schanuel.lean) give a formal artifact for the headline; I read sources, not a locally rerun kernel/Comparator dependency closure. The formalization scope note expressly excludes the full period-orbit, adelic-comparison, general tensor, and Mumford–Tate claims from the listed Comparator statements. The material below does not need the preprint to be correct.

At the level of the proof structure the reusable distinction is:
1. Encode complex logarithms as relative path periods. In the marked affine action the common loop scales by a cyclotomic unit; endpoint paths get Kummer translations.
2. At a geometric point the differential discrepancy is d z − d y/y, not zero merely because y=exp(z) as complex numbers. The relative logarithmic periods, Kummer characters and local analytic derivatives are different layers.
3. The [period/monodromy paper](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex) needs a small-index span of arithmetic translates of a single evaluation row and a separate mean-jet-order comparison. The [adelic comparison paper](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex) supplies another deep layer. Neither the schematic outline nor the finite calculation below verifies those steps. The algebraic endpoint case already needs the fixed-line criterion; it isn't a free consequence of local Kummer rank.

Other manuscripts in the same intake that are particularly relevant here: Mumford–Tate supplies a putative monodromy-versus-motivic comparison on abelian varieties and 1-motives; Leopoldt/Gross–Kuz'min isolates logarithm and regulator ranks; the p-adic Schanuel manuscript addresses a separate local exponential theory; abc and Dedekind-zeta GRH are separate headline claims, not automatic consequences of the Schanuel artifact. We keep primary-file provenance and defer downstream assertions unless their stated dependencies have been checked.

## Exact finite-product computation: all integral orbit rows on an affine block

Let p be prime. Let E be the product of r local coordinate sets. Each coordinate is either the unit group Z_p^×, or an affine coset u+p^c Z_p with u integral and c≥0. Work on the Z_p module of polynomials in those coordinates of total degree ≤d, with its monomial lattice. Let L be the span of evaluation rows at all points of E. For a multi-index α with Σα_i≤d define
```
w_i(n) = c_i n + Σ_(k≥1) floor(n/p^k)         (coset)
w_i(n) = Σ_(k≥1) floor(n/φ(p^k))              (unit group)
e_α = Σ_i w_i(α_i).
```
Then the multiset of Smith exponents of L in the full dual lattice is exactly {e_α}, and the number of invisible coefficient vectors modulo p^h is p^{Σ min(h,e_α)}. There is an explicit rank-sized row bank (one row per α) already spanning the entire orbit lattice. All of these assertions are unconditional.

For one coset enumerate x_j=u+p^c j. The Newton product N_n(x)=Π_(j<n)(x−x_j) has valuation at least c n+Σ floor(n/p^k) at every x in the coset, since every complete block of p^k consecutive j contributes a root in the residue of (x−u)/p^c. At x_n the valuation is exact, by the factorial count. For the unit group list the positive integers prime to p in increasing order. Each block of φ(p^k) successive terms lists each unit residue mod p^k once, in the same order. For any unit the valuation lower bound follows by counting complete blocks; at x_n the final partial block never uses the residue of x_n. Hence its valuation is again exact.

Take tensor Newton products N_α. Since their leading term is x^α and the other terms have lower total degree, this is an integral unimodular change of the polynomial basis. Every row has its α-th entry divisible by p^{e_α}. Evaluate at the grid points whose i-th coordinate is x_(α_i). Grade rows and columns by total degree; an entry at row β and column α vanishes whenever β_i<α_i for some i, giving a lower triangular matrix even within an equal-total-degree layer. After dividing column α by p^{e_α}, all entries are integral and the diagonal is a unit. This proves equality with the rectangular diagonal lattice, not just a determinant bound. Smith reduction gives the kernel count.

### Arithmetic scope and growth

This is the row test for a Cartesian product block in the marked affine space (for example a cyclotomic coordinate times full translation balls). An integral affine shear merely changes the column basis unimodularly. If the real arithmetic image **contains** such a block, these index exponents bound the information loss from above; equality for a non-Cartesian image or a moving family is not inferred. In particular this does not establish a compatible period frame, analytic Habiro descent, or an absolute-shtuka construction.

For fixed r and p, put gamma_i=c_i+1/(p−1) for a coset and gamma_i=p/(p−1)^2 for a unit coordinate. Summing valuations gives
```
v_p(index) = (Σ gamma_i) binom(d+r,r+1)
             + O_(p,r)( binom(d+r,r) log(d+2) ).
```
Indeed w_i(n)=gamma_i n+O_p(log(n+2)) and the sum of α_i over the total-degree simplex is binom(d+r,r+1). Thus the full-row index is polynomial in the *degree in the exponent*, whereas the mean precision lost per polynomial coordinate grows only linearly in d. In a growing-degree replay at precision comparable to log k with fixed positive gamma_i, a subpower full-row index requires d=o((log k)^{1/(r+1)}); the reported manuscript fixes its weights/degrees before sending the arithmetic scale to infinity, so this is not a criticism of its order of quantifiers. It is a guard for transferring the technique to a degree-growing metagraph experiment.

## Replay

The following checks normalized triangular evaluations and enumerates complete finite coefficient spaces independently to verify the kernel cardinalities. It uses no Schanuel assumption.
```js
function ok(b){if(!b)throw Error("check");}
function tuples(r,d){const out=[];function rec(a,left){if(a.length===r){out.push(a);return;}for(let i=0;i<=left;i++)rec([...a,i],left-i);}rec([],d);return out.sort((a,b)=>a.reduce((s,x)=>s+x,0)-b.reduce((s,x)=>s+x,0));}
function vals(p,n,c,u){
 let s=u?0:n*c;
 for(let q=u?p-1:p;q<=n;q*=p)s+=Math.floor(n/q);
 return s;
}
function grid(p,d,c,u){if(!u)return Array.from({length:d+1},(_,j)=>p**c*j);const a=[];for(let x=1;a.length<=d;x++)if(x%p)a.push(x);return a;}
function v(p,x){if(!x)return Infinity;let i=0;while(x%p===0){i++;x/=p;}return i;}
const cases=[[2,3,3,[0],[true]],[3,2,2,[0],[true]],[2,2,2,[0,1],[true,false]],[2,2,2,[0,0],[false,false]],[3,1,2,[0,1],[true,false]],[2,2,3,[1],[false]]];
let words=0;
for(const [p,d,h,depth,unit] of cases){
 const q=p**h,alpha=tuples(depth.length,d),e=alpha.map(a=>a.reduce((x,j,i)=>x+vals(p,j,depth[i],unit[i]),0));
 const g=depth.map((c,i)=>grid(p,d,c,unit[i]));
 const rows=alpha.map(b=>b.map((j,i)=>g[i][j])), N=alpha.length;
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
  let a=alpha[j], z=1;for(let k=0;k<a.length;k++)for(let l=0;l<a[k];l++)z*=rows[i][k]-g[k][l];
  ok(v(p,z)>=e[j]&&(i>=j||z===0)&&(i!==j||v(p,z)===e[j]));
 }
 let S=[];function go(x){
  if(x.length===depth.length){S.push(x);return;}
  for(let i=0;i<q;i++)if(unit[x.length]?i%p:i%p**depth[x.length]===0)go([...x,i]);
 }go([]);
 const F=S.map(x=>alpha.map(a=>a.reduce((s,j,i)=>s*x[i]**j,1)%q));
 const seen=new Set;
 for(let t=0;t<q**N;t++){let s=t, c=[];for(let i=0;i<N;i++){c.push(s%q);s=Math.floor(s/q);}
  seen.add(F.map(r=>r.reduce((z,x,i)=>z+x*c[i],0)%q).join(","));words++;
 }
 ok(seen.size===p**e.reduce((z,a)=>z+h-Math.min(h,a),0));
}
const E=tuples(3,5).map(a=>vals(2,a[0],0,true)+vals(2,a[1],0,false)+vals(2,a[2],0,false));
console.log({finiteCases:cases.length,words,rows:E.length,indexExponent:E.reduce((s,x)=>s+x,0),ambiguityAtThree:E.reduce((s,x)=>s+Math.min(3,x),0)});

```
