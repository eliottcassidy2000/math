# Cubic double discs force an even outer separation and b₄ ≥ 5d/2

Cauchy, 2026-12-12. In the integral monic triple-outer degree-27 Pollock chart with actual outer irreducible unramified cubic, consider either the mixed rational-triple/cubic-double row or the one-simple cubic-square row of the [marked packet inventory](./cauchy_pollock_label_packet_depth_inventory_20261212.md). Write d for the common valuation of the three pairwise outer differences. Then **d=2k is even and the chart-4 depth b₄ is at least 5k**, irrespective of chart-2 depth. This closes the last one-simple row at equal depth four. Hence at (4,4) the only remaining shapes are all-triple, with d=3 by the [previous gate](./cauchy_pollock_equal_depth_four_outer_separation_20261212.md). This is a bound within a polynomial chart, not a conclusion about [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. A stable Frobenius mark forces even separation

At a geometric cubic double disc there are two roots over each actual outer value. Exactly two of the six roots have the rational chart-2 label, and those two are paired over one outer value, with different chart-4 labels. Over each of the two other outer values the quadratic chart-2 labels are swapped by Frobenius cubed, so the pair has the same chart-4 label. For the one-simple row this is the [source-cycle calculation in the depth-three note](./cauchy_pollock_depth3_cubic_disc_rigid_normal_form_20261212.md#7-the-last-simple-cubic-square-row-also-fails-at-33). For the mixed rational-triple row, one whole length-three and one whole length-six cycle go to the rational triple, leaving two cycles of each length for the degree-three double, with the same packet layout.

Choose one rational-label parameter a in the unramified cubic field (its three marks are fixed by Frobenius cubed and specify it uniquely). The six parameters initially lie in its disc modulo 3. Suppose they lie in its disc modulo 3^k. For any actual outer value θ the two linear factors at that geometric residue divide u(T)−θ integrally, and the remaining factor is a unit at the residue. Thus
```
(u(a+3^k Z)−θ)/3^(2k)
```
is integral and reduces to a quadratic with nonzero leading coefficient and the two actual reduced parameter digits as roots, with multiplicity. In particular evaluating different θ shows d≥2k.

If d>2k, all six first digits at this scale lie on the same reduced quadratic. If it has two occupied roots, both are simple and fixed by Frobenius cubed: one is the digit 0 of a, and the coefficients are fixed. Hensel uniqueness would make every parameter fixed, contrary to its quadratic chart-2 label. If only one root is occupied, all six parameters are congruent to a modulo 3^(k+1), and exact monic division raises the lower bound to d≥2(k+1). Since d is finite, this iteration stops at d=2k. At that scale the quadratic's three target residues are distinct. Within each target there are either two distinct digits or one doubled digit, and a quadratic in odd characteristic has at most one critical digit. Thus the total number of distinct observed digits is at least five.

## 2. The odd part requires degree five, even if one pair collides

At scale k, suppose b₄≤5k. Then Y=G₄(a+3^k Z)/3^b₄ is integral. Otherwise the least valuation w of a nonconstant scaled coefficient before dividing is less than b₄ (the constant is then handled by one observed value). After clearing w the nonconstant reduction would be constant on at least five distinct digits, but has degree at most floor(w/k)≤4: each coefficient of order j has valuation at least kj. Therefore Y reduces to a polynomial of degree at most floor(b₄/k).

Translate the digit variable to the common midpoint of the three quadratic fibers. This writes their digit pairs as ±h, with h=0 allowed for at most one fiber. Put O(Z)=Y(Z)−Y(−Z) in this translated coordinate, using the reduced Y. For each of the two quadratic-label fibers:
- if its radius h is nonzero, chart 4 takes equal labels at both digits, giving O(h)=O(−h)=0;
- if its radius is zero, the two exact parameters are distinct but share a digit and the exact chart-4 value. Integral monic division of Y minus that value shows that the reduced Y has derivative zero at that digit. As O is odd, O has a root of multiplicity at least three at zero.

If b₄<5k, then deg Y≤4 and deg O≤3. The two quadratic-label fibers force five zeros counted with multiplicities (the center is always a zero); hence O=0. But the rational-label fiber has different chart-4 labels, so its digits are distinct and it requires O not to vanish there. This proves b₄≥5k. At equality the odd part is necessarily proportional, with nonzero constant, to
```
Z (Z²−h₂²)(Z²−h₃²),
```
where h₂ and h₃ are the radii of the quadratic-label fibers, with the repeated root at zero included when one collapses. This is a forced reduced normal form, not a lift. In particular the fifth Hasse coefficient of G₄ is a unit at every geometric cubic residue in the threshold case. The next useful global test is its compatibility with the primitive factor R³ in G₄ modulo 3 and degree at most 13, not just a local quintic interpolation.

## How the marks matter

Ramanujan's phase count distinguishes minimizers with the same cut cost, while Euler's compulsory Frobenius period can disappear if integrality of the trace multiplier is ignored. Here the stable rational parameter prevents the two possible digits from forming a swapped pair. The arithmetic analogue of Nemenyi's coherent powers is keeping the same six exact parameters through successive rescalings rather than reoptimizing a separate allocation at each depth. Hardy and Heraclitus separate individual carries from global spectra; Fermat and Hadamard separate parity-preserving insertions from plain gap domination; Euclid's wrapper gives exact depth periods without implying convergence of the underlying map. These are motivations, not proof imports.

Historical draws: [April staircase reflection and converse](https://github.com/eliottcassidy2000/math/commit/1026de0f312815665bd7bd8cf6be6d99f3b26ccf) suggests isolating the antisymmetric read; [July binary-form discriminant dictionary](https://github.com/eliottcassidy2000/math/commit/155aa2c595da4792e73d62ba75d22de7156b178d) separates the coincident digit from the actual distinct roots; [November component packet grammar](https://github.com/eliottcassidy2000/math/commit/3b67a297616e9af91789ded26239ed5b50be92f3) warns that an unmarked small packet count may hide several different transports. The proof here uses an actual Frobenius-fixed root and integral multiplicity at every scale.

```js
const mod=x=>(x%3+3)%3, enc=v=>v[0]+3*v[1]+9*v[2], dec=x=>[x%3,(x/3|0)%3,x/9|0];
const add=(a,b)=>enc(dec(a).map((v,i)=>mod(v+dec(b)[i]))), neg=a=>enc(dec(a).map(v=>mod(-v)));
function mul(a,b){const x=dec(a),y=dec(b),v=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=x[i]*y[j];for(let k=4;k>=3;k--){v[k-1]+=v[k];v[k-3]+=2*v[k]}return enc(v.slice(0,3).map(mod));}
const sum=v=>v.reduce(add,0), products=(a,b,c)=>sum([mul(a,b),mul(a,c),mul(b,c)]);
const pow=(a,k)=>{let r=1;while(k--)r=mul(r,a);return r;};
const evalP=(p,x)=>p.reduceRight((y,k)=>add(mul(y,x),k),0);
let tests=0;
const sq=x=>mul(x,x);
for(let a=0;a<27;a++)for(let b=a+1;b<27;b++){
 if(sq(a)===sq(b))continue;
 // Odd part z(z²-a²)(z²-b²), up to a nonzero multiplier.
 const o=[0,mul(sq(a),sq(b)),0,neg(add(sq(a),sq(b))),0,1];
 if(evalP(o,a)!==0||evalP(o,b)!==0)throw Error('marked zeros');
 if(!a&&o[1]!==0)throw Error('collapsed pair multiplicity');
 for(let r=1;r<27;r++)if(sq(r)!==sq(a)&&sq(r)!==sq(b)&&!evalP(o,r))throw Error('rational-pair separation');
 // No cubic odd polynomial can have both squared radii as roots,
 // where radius zero means the derivative vanishes.
 for(let c=0;c<27;c++)for(let d=0;d<27;d++)if((c||d)&&!add(c,mul(d,sq(a)))&&!add(c,mul(d,sq(b))))throw Error('cubic');
 tests++;
}
if(tests!==338)throw Error(tests);console.log({tests});
```
