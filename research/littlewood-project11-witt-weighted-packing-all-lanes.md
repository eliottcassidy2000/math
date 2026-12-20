# Weighted Witt packing: an exact group-partition theorem

Let q=p^f, Q=q^e. Take m equal-depth Witt lanes W_d(F_Q), with positive lane weights w_1≤…≤w_m and coordinate weights p^j w_i. Consider **W_d(F_q)-linear** retractions onto the named W_d(F_q)^m, reading the full finite target function space. For q=p, linearity is automatic for an additive retraction. The exact strict source cutoff is
```
1 + (1+p+…+p^(d−1)) F_m,
F_0=0,
F_i=min over 1≤r≤min(e,i) of [F_(i−r)+(Q−q^(e−r)) w_i].
```
Thus contiguous groups of size at most e are optimal. Each group pays only for its heaviest lane, with size-dependent coefficient Q−q^(e−r). For binary F2⊂F4 this closes the [three-lane switch](https://github.com/eliottcassidy2000/math/blob/fa6039405a1e2c89a0857329c65ced4e840a788e/research/project11-witt-weighted-binary-three-lane-all-depths.md) at every lane count: only adjacent pairs and singletons are needed. For larger q, this does not address arbitrary F_p-additive but non-F_q-linear maps. Nor does it handle nonlinear maps, a Frobenius symmetry constraint, or integral descent.

## 1. One-lane contributions in a Frobenius-stable quotient

At depth one a linear retraction has coordinates
```
R_i(X) = Σ_l Σ_(j=0)^(e−1) c_(i,l,j) X_l^(q^j).
```
Let C_(l,j) be the corresponding column in F_Q^m. Since outputs are in F_q, raising R_i to q fixes that function. Uniqueness of reduced exponent polynomials implies C_(l,j+1)=C_(l,j)^q cyclically. Further Σ_j C_(l,j)=e_l, the l-th standard basis vector, by retraction on the named subfield coordinate.

Process the lanes in **decreasing order of weight**, keeping the span of all processed columns. This span is Frobenius-stable. In its quotient, a new lane contributes one cyclic Frobenius orbit, of rank r between 0 and e. If r>0, its last r columns (the highest powers) are independent and span the orbit: an earlier dependence in any consecutive initial segment would make that segment's span Frobenius-stable, because its last image would already be in the span and Frobenius is invertible. It would then contain the entire orbit, contradicting the rank. Choose these last r columns and continue. The union of all chosen columns is a basis.

After k processed lanes the accumulated rank is at least k, because the span contains those k named coordinate vectors. Every lane contributing r>0 can therefore be matched to r−1 later lanes contributing zero: keep one available token for every excess column, and spend one when a zero-rank lane arrives. The prefix rank inequality prevents exhaustion; final rank m uses every token. Each resulting group has r lanes, headed by its heaviest lane, and the chosen basis has weighted cost exactly
```
(q−1) Σ_(j=e−r)^(e−1) q^j w_head = (Q−q^(e−r)) w_head
```
on that group, when each selected column is read q−1 times.

## 2. Why the basis is a real kernel-indicator witness

In the zero-fiber indicator ∏_i(1−R_i^(q−1)), a chosen independent set of m column symbols occurs with exponent q−1 on each of its symbols, with nonzero coefficient. Set other formal symbols to zero and work modulo Y_i^q=0 for the selected symbols. The coefficient of ∏Y_i^(q−1) in the top-degree part is, up to sign, the determinant of the chosen coefficient matrix to the power q−1. Elementary row operations verify this: swaps and scalings act by the indicated determinant, and in a transvection the extra terms on the receiving factor have too high an exponent on the already-saturated donating factor. Equivalently linear substitutions preserve the truncated ideal in characteristic p because q is a p-power and act on its one-dimensional top degree by this character.

Returning to the coordinate variables cannot cancel that coefficient. The desired exponent vector has base-q digit sum exactly m(q−1) across its coordinates. A repeated-symbol carry (exponent ≥q on any of its digit positions) reduces that sum by q−1; a carry beyond the final digit wraps to the first, using X^Q=X, and still reduces the sum by q−1. Terms with fewer formal symbols likewise cannot reach the named digit sum. Without any carry the digit marks are unique. Thus the basis from section 1 witnesses a degree at least the cost of its grouping.

## 3. Sharpness, contiguity, and lift to all digits

For a group of r≤e lanes, use the [marked packed field map](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b6f53c069b3618044dbf0411e760f0acac08c68d/research/shannon-project11-witt-packed-depth-one-point-cutoff.md) and its [lifted subspace polynomial](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4abd53b113c6aa94624ea7656180348132b36b9d/research/shannon-project11-witt-packed-point-cutoff-all-depths.md). Bounding every lane weight by the heaviest w in its group gives degree w(Q−q^(e−r)) per first digit, and the lifted full-function bound multiplies by 1+p+…+p^(d−1). Disjoint groups combine by products of their indicators. For any partition, sort the groups by nondecreasing heaviest weight and replace them by consecutive groups of the same respective sizes. Each new group maximum is no larger: the original first k groups already provide enough lanes below their kth maximum. This proves the prefix dynamic program.

For the lower lift, on each nonempty top-digit kernel fiber the retraction has the same depth-one linear part, up to a common Frobenius change of its coefficients. In Witt coordinates, multiplication by p^j sends the base digit to its p^j-th power, which explains that change. The top slices are translates of this fixed kernel. A monomial of maximal weighted degree in the reduced indicator has the same coefficient in all translates, since translation only lowers individual exponents and cannot alter any coefficient of maximal weighted degree. Its coefficient function on lower coordinates is a fixed nonzero scalar times the entire lower kernel indicator. Indeed an additive retraction induces a retraction at lower depth, and every lower kernel tuple lifts to some kernel tuple by subtracting a target correction in the discarded layer. Repeating this argument gives a single monomial contributing at least F_m in each normalized digit weight. This proves the sharp cutoff.

For four binary weights a≤b≤c≤d the five undominated costs are
```
2(a+b+c+d), 2a+2b+3d, 2a+3c+2d, 3b+2c+2d, 3b+3d.
```
The greedy-rank proof makes an enumeration unnecessary; a 65,536-matrix depth-one check independently found the corresponding suffix-dominance witness classes 48064,13888,2976,448,160, with none left over. The [mixed-depth theorem](https://github.com/eliottcassidy2000/math/blob/56d5980132e75d11756a7fc83b83209c6ee63a7f/research/littlewood-project11-witt-packed-unequal-depths.md) explains why the same grouping should not cross cohort lengths.

## Four-lane check

```js
const n=4, T=[[8,6,4,2],[7,5,3,3],[7,5,5,2],[7,7,4,2],[6,6,3,3]], MS=[];
function mulA(v){const h=v&0xaa;return ((v&0x55)<<1)^(h>>1)^h;}
for(let s=0;s<256;s++){let ix=[],w=[0,0,0,0];for(let j=0;j<8;j++)if(s>>j&1){ix.push(j);w[j>>1]+=j%2?2:1;}if(ix.length!==4)continue;const t=w.map((_,j)=>w.slice(j).reduce((a,b)=>a+b,0));const low=T.findIndex(x=>x.every((v,j)=>t[j]>=v));if(low>=0)MS.push({ix,low,t});}
MS.sort((a,b)=>a.low-b.low||b.t[0]-a.t[0]); const co=new Int32Array(8), hist=[0,0,0,0,0],P=new Int32Array(8);
const spread=Array.from({length:16},(_,b)=>((b&1)|((b&2)<<1)|((b&4)<<2)|((b&8)<<3)));
function independent(ix){P.fill(0);for(const j of ix){let v=co[j];for(let k=0;k<2;k++){let s=k?mulA(v):v;for(let h=7;h>=0;h--)if((s>>h)&1){if(P[h])s^=P[h];else{P[h]=s;break;}}if(!s)return false;}}return true;}
let bad=[];
for(let b=0;b<65536;b++){for(let j=0;j<n;j++){let w=spread[(b>>(4*j))&15];co[2*j]=w^(3<<(2*j));co[2*j+1]=w^(2<<(2*j));}
 const a=MS.find(x=>independent(x.ix));if(!a){bad.push(b);if(bad.length===20)break;}else hist[a.low]++;
}
if(bad.length||String(hist)!=="48064,13888,2976,448,160")throw Error("census");
console.log(hist);
```
