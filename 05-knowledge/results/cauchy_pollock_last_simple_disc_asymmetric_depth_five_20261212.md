# Two shallow digits force at least seven deep digits on the last simple Pollock branch

> **Superseded as a live search branch:** [the exact label-packet bound](./cauchy_pollock_label_packet_depth_inventory_20261212.md) (Parmenides; full allocation replay by Cauchy) rules out chart-2 depth two in the entire one-simple case. The conditional interpolation calculations below are retained for reference.

Cauchy, 2026-12-12. In the [integral monic triple-outer opposite Pollock chart](./cauchy_pollock_last_simple_disc_label_budget_20261212.md), with read degrees at most 13 and aligned difference degree at most 11, suppose the remaining single simple inner residue occurs. It is rational and the actual outer cubic is irreducible unramified. Write the two reads as k_j=3^(−b_j)G_j, with G_j integral primitive. Then **b₂≥2, and b₂=2 forces b₄≥7**. More precisely the three remaining residue shapes force lower bounds 11, 8, and 7, respectively. In the cubic-square shape both depths are already equal, so there b₂=b₄≥3. None of these constraints settles whether the clock exists, and [Pollock remains open](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## The first digit is too shallow

At every nonsimple residue disc the primitive reduction of G₂ is at least double, since it is divisible by the reduced inner fiber F. All parameter fields here are unramified. If b₂=1 then its Taylor term in the first digit vanishes, making chart 2 constant in each nonsimple disc. The simple disc is already constant for chart 2. Thus every disc of inner multiplicity m contributes a zero of G₂ mod 3 of order at least 3m, by subtracting the common scaled label before reduction. Their sum is 27, more than degree 13.

## The rational center and the two distinct residue fields

Assume b₂=2. The cubic-square shape from the earlier replay forces equal depths and is ruled out by [Shannon’s unramified depth-two exclusion](./shannon_pollock_triple_coalescence_two_digit_multiplicity_20261211.md). The other three shapes have all residues rational and a thick disc of unique largest multiplicity m=8,6,5 respectively. The marked six-cycle replay below verifies that this thick disc contains all three chart-2 labels; its inventory, in rational/quadratic/quadratic label order, is respectively (6,9,9), (6,6,6), (3,6,6).

Choose a rational integral lift a of this thick residue x. Write t=a+3z. The Hasse coefficients of G₂ at a of orders 1 and 2 are zero modulo 3 (its reduction vanishes to order at least m), and G₂ at every actual parameter is divisible by 9. It follows that G₂(a) is divisible by 9 as well, and the label reduction at the parameters is
```
G₂(t)/9 mod 3 = G₂(a)/9 + (G₂′(a)/3) z mod 3 .
```
This affine map is nonconstant because all three labels occur. Thus every first digit z mod 3 in the thick disc belongs to F₉, and the three chart-2 labels give three distinct such digits.

Let V be the smallest 3-adic valuation of a nonconstant coefficient of u(a+3Z) as a polynomial in Z. After subtracting its *rational* constant term u(a) and dividing by 3^V, the reduced polynomial is nonconstant and belongs to F₃[Z]. At a parameter its value is both in F₉ (by the digit just obtained) and in F₂₇ (the normalized outer value). Hence it is in F₃. All three outer values are conjugate, and u(a) is rational, so their normalized residues must be the same. This compares the actual normalized values, not just their differences: in characteristic three an irreducible cubic can have two roots whose difference lies in the base field.

The reduction of u−y has multiplicity m≥5 at x. If V≤3, orders 1 through 3 of u at a vanish modulo 3, so the nonconstant reduced polynomial has degree at most V−1≤2. It cannot take the same value at the three distinct chart-2 digits. Thus V≥4. And the three outer values are actually congruent modulo 3^(V+1), by the F₃ argument above. Let d be their common pairwise separation valuation; d≥V+1≥5. In the simple disc u is an isometry, and chart 4 takes three distinct labels with unit differences. Evaluating the integral G₄ on two parameters there now gives b₄≥d≥5.

The first-Hasse argument gives a direct preliminary bound. Exact root counts in two nested discs sharpen it as follows.

## Stronger two-level bound: the exact number of roots in a disc fixes its scale

The depth-five calculation above needs only Hasse coefficients of orders up to three. Counting all roots gives the stronger lower bounds **11, 8, 7**, respectively, for b₄ in the three all-rational rows.

Use this elementary rescaling fact over the common unramified field. At an integral center c suppose P mod 3 minus a residue y has a zero of multiplicity n, and there are n integral roots of P(T)=λ in the disc c+3O. Let W be the minimum valuation of the nonconstant coefficients of P(c+3Z). Since the order-n Hasse coefficient of P at c is a unit, W≤n. Evaluating one root shows (λ−P(c))/3^W is integral. Divide the rescaled polynomial minus that integral constant by the monic product of the n integral linear root factors. Polynomial division stays integral, and the quotient is exact. Reduction retains that monic factor, so the reduced polynomial has degree at least n. Its degree is at most W, since every term of degree k>W starts with the factor 3^k. Thus W=n. Moreover the reduced polynomial has degree exactly n and the multiplicities of its reduced roots are exactly the numbers of those n roots with the corresponding first digits.

Apply this to the thick rational disc with P=u and n=m. Thus V=m exactly. For any prescribed chart-2 label ℓ, the Frobenius-square action fixes that label and cycles the three outer roots while preserving the rational thick disc. So the number of corresponding roots above each outer value is n_ℓ, exactly one third of the verified label inventory. In the first rescaling, all those roots have the same first digit z_ℓ, and distinct ℓ give distinct digits. The reduced rescaled polynomial minus the common outer residue thus has multiplicity exactly n_ℓ at z_ℓ.

Now apply the rescaling fact a second time at an integral lift of z_ℓ in the common unramified field. For *each* of the three outer values, evaluating its n_ℓ roots shows that the normalized outer value differs from this fixed second center read by a multiple of 3^n_ℓ. Hence the original outer separation d is at least m+n_ℓ. Maximize over ℓ and use b₄≥d on the simple disc:
```
thick multiplicity 8 : n_ℓ = (2,3,3),   b₄ ≥ 11
thick multiplicity 6 : n_ℓ = (2,2,2),   b₄ ≥  8
thick multiplicity 5 : n_ℓ = (1,2,2),   b₄ ≥  7 .
```
This closes shallow-two chart-4 depths through six on the entire single-simple branch, but does not handle b₂≥3, no-simple inners, or any case without the integral monic marked grid. The next test is whether the largest second-level multiplicity can actually realize its earliest allowed outer split while keeping all label phases. The root-counting fact is a direct calculation in integral polynomial division, not an estimate on approximate zeros.

## Method and exact replay

Heraclitus’s near-center packet test prompted isolating the first contributing digit rather than bounding the entire discrepancy cumulatively. Lagrange’s intrinsic marked row recovery and Ramanujan’s two-moment decoder both distinguish a hidden state from an observational quotient. Here the field of the parameter digit is recovered from a nonconstant affine read, while the outer value lies in a different fixed field.

Fresh historical parallels: [May Zeckendorf tournament pair transfer](https://github.com/eliottcassidy2000/math/commit/3f7707885374c5317349ee27045e3970c3856dee) suggests extracting the low-dimensional transfer before reading the whole board; [August confluent Hasse observer](https://github.com/eliottcassidy2000/math/commit/8840a72c6631b1f40d99fd11b8ce01bfd575d5fe) keeps the first detected jet distinct from multiplicity; [October valuation hierarchy audit](https://github.com/eliottcassidy2000/math/commit/742b2da433aada661d8a5093d8e540e6ed7dc63b) suggests fixing the true rational center before comparing least distinguishing levels. None imports a theorem about Pollock.

```js
const sig=([o,a,b])=>[(o+1)%3,[0,2,1][a],(b+1)%3],src=[], seen=new Set();
for(let o=0;o<3;o++)for(let a=0;a<3;a++)for(let b=0;b<3;b++){
 let x=[o,a,b],z=[];while(!seen.has(x.join())){seen.add(x.join());z.push(x);x=sig(x)}
 if(z.length)src.push(z);
}
function* parts(i,blocks){if(i===6){yield blocks.map(x=>[...x]);return}for(const b of [...blocks]){b.push(i);yield* parts(i+1,blocks);b.pop()}blocks.push([i]);yield* parts(i+1,blocks);blocks.pop()}
function* config(B){
 for(const d of [1,2,3,6])if(B.every(i=>src[i].length%d===0)){
  const p=[0];function* phases(k){if(k===B.length){yield [...p];return}for(let s=0;s<d;s++){p.push(s);yield* phases(k+1);p.pop()}}
  for(const phase of phases(1)){
   const c=Array.from({length:d},()=>Array.from({length:3},()=>[0,0,0]));for(const [j,i] of B.entries())for(const [t,x] of src[i].entries()){
    const a=c[(t+phase[j])%d];for(let g=0;g<3;g++)a[g][x[g]]++
   }
   const m=c[0][0][0];if(c.some(a=>a[0].some(v=>v!==m)))continue;
   const excess=[1,2].map(g=>c.reduce((s,a)=>s+Math.max(...a[g])-m,0));
   yield {d,m,excess,B,phase,mark:c[0][1]};
  }
 }
}
const shapes={},ex={},all={},penalties={},large={};let limit=0;
for(const P of parts(0,[])){
 const banks=P.map(B=>[...config(B)]);
 function rec(k,v,x,y){if(x>4||y>4)return;if(k===banks.length){
  if([1,2,3,6].some(d=>v.filter(z=>z.d===d).length>({1:3,2:3,3:8,6:116})[d]))return;
  const s=v.reduce((a,b)=>a+(b.m===1?b.d:0),0);
  all[s]=(all[s]||0)+1;
  if(s===1){const key=v.map(p=>p.d+":"+p.m).sort().join(",");shapes[key]=(shapes[key]||0)+1;(penalties[key]??=new Set()).add(x+','+y);ex[key]??=v;if(v.every(q=>q.d===1)){const L=v.reduce((a,b)=>a.m>b.m?a:b);if(L.m<5||Math.min(...L.mark)<=0)throw Error('large labels');const z=L.mark.join('/');(large[key]??=new Set()).add(z);}limit++}return
 }for(const a of banks[k])rec(k+1,[...v,a],x+a.excess[0],y+a.excess[1]);}
 rec(0,[],0,0)
}
const inv=Object.fromEntries(Object.entries(large).map(([k,v])=>[k,[...v]]));
if(limit!==39 || JSON.stringify(inv)!==JSON.stringify({"1:1,1:8":["6/9/9"],"1:1,1:2,1:6":["6/6/6"],"1:1,1:3,1:5":["3/6/6"]}))throw Error('inventory');
console.log(inv);
```
