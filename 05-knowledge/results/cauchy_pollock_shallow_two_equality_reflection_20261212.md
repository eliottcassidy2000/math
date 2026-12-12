# The depth-11 endpoint fails in the largest Pollock residue disc

> **Superseded as a live search branch:** [the exact label-packet bound](./cauchy_pollock_label_packet_depth_inventory_20261212.md) (Parmenides; full allocation replay by Cauchy) rules out chart-2 depth two in the entire one-simple case. The conditional interpolation calculations below are retained for reference.

Cauchy, 2026-12-12. Continue the [two-level depth bound](./cauchy_pollock_last_simple_disc_asymmetric_depth_five_20261212.md) in the integral monic opposite Pollock chart with one simple inner residue, unramified irreducible outer cubic and chart-2 depth 2. For largest multiplicities 8, 6, 5 the previous lower bounds on chart-4 depth were 11, 8, 7. **The 11 endpoint is impossible: the multiplicity-eight row needs depth at least 12.** In the other two rows their endpoints require the two quadratic-label phases to omit the phase selected at the simple disc. This keeps only 3 of 9 and 6 of 18 abstract allocations, respectively. This does not verify that any of those survivors lift.

## Two integral reads on the same second digit

Let m be the largest thick-disc multiplicity and n=max n_ℓ the maximum occupancy of one chart-2 label per outer level there. Work at the putative endpoint b₄=m+n. The previously proved common outer separation is then exactly m+n: it is at least m+n by the two-level lemma, and at most b₄ by the simple disc. Let a be the rational center of the thick disc and use first digit Z=(T−a)/3. Its three chart-2 digits z_ℓ lie in F₉. In any child of maximal multiplicity n, chart 4 occupies n distinct labels for each outer value; also each chart-4 label occurs n times across the child. The latter follows because Frobenius squared cycles the chart-4 labels and outer levels, and preserves this child. Use an integral lift c of z_ℓ in the unramified quadratic field and second digit Y=(Z−c)/3.

For clarity, a repeatedly used valuation fact is the following. Center an integral polynomial on a parameter disc, and normalize its nonconstant coefficients by their minimum valuation. Subtracting a target value which it attains at an integral parameter gives an integral polynomial after this normalization. If the read takes that value at h distinct parameters of the disc, its reduction has degree at least h by exact division by the monic product of those h integral factors.

Let w be the minimum valuation of the nonconstant coefficients of G₄(a+3Z). In the first disc each chart-4 label occurs m times: Frobenius, which fixes the rational residue, cycles the labels, and there are 3m points. Since the coefficient of Z^k starts at valuation k, the valuation fact gives w≥m. If w>m, in the second coordinate Y the coefficient of Y^k starts at least at w+k. For a fixed chart-4 label there are n distinct points in the child, so the degree of the primitive reduction after scaling there must be at least n. This forces the minimum nonconstant valuation in Y to be ≥w+n>m+n. Then all chart-4 labels in the child agree after dividing by 3^(m+n), impossible. Thus w=m. The first-scale reduction of 3^(−m)G₄(a+3Z) vanishes with exactly the same multiplicities n_ℓ at the three digits as the first-scale outer polynomial minus its common value: take any one chart-4 label (its scaled target reduces to zero) and keep its full m-factor monic product. Both reductions have degree m and are proportional by a nonzero constant in F₃, since a is rational.

At the second scale each read therefore has degree n in Y after normalization to depth m+n. This follows from the same monic factor argument and the unit order-n Hasse coefficient of its first-scale polynomial. The leading-coefficient ratio belongs to F₃* (the ratio just obtained at the first scale). All coefficients now live in F₉. The constants are integral after normalization because each read attains an integral normalized target. On the simple disc, the unit divided difference of u and b₄=d give a nonconstant affine map over F₃ from the normalized outer residues to the chart-4 residues. One can take a rational lift η of the common outer value mod 3^d, then lift the simple root over η in Q₃ and expand both reads there. After this fixed affine adjustment of the outer read, call the two reduced polynomials U(Y), K(Y). Their outputs both lie in the same set A of three chart-4 roots; their leading ratio is still +1 or −1.

Recall that A consists of the roots of X³−X²+1 over F₃, all in F₂₇ outside F₃, with sum 1 and pair sum 0. Its six unordered sums (allowing doubles) are distinct: the only possible collision between a doubled root and the sum of the remaining pair would give trace zero. Its six ordered nonzero differences are also distinct (a collision would be a progression, again giving trace zero).

## The cubic reflection obstruction

For m=8 take a quadratic-label child of size n=3. All nine ordered pairs from A×A must appear as (U(Y),K(Y)), so their second digits are nine distinct points, and both polynomials have degree three.

If the leading coefficients agree, K−U has degree at most two but vanishes at all three diagonal digits. It would be identically zero, inconsistent with the off-diagonal points.

If the leading coefficients are opposite, S=U+K has degree at most two. The three off-diagonal unordered sums each occur twice; the three diagonal sums are distinct from them. Hence S is quadratic, and its reflection Y↦C−Y over F₉ interchanges the two digits of each off-diagonal pair. It follows at those six distinct digits that K(Y)=U(C−Y), so the two cubics agree as polynomials in this identity. Now U(Y)−U(C−Y) has degree three (characteristic 3 is not 2) and vanishes at the three diagonal digits. It also vanishes at C/2, which belongs to F₉. Thus one diagonal digit lies in F₉. Its U value would lie in F₉∩F₂₇=F₃, whereas A has no such value. This rules out depth 11 in the m=8 row.

## The quadratic endpoints and a marked phase check

When n=2, Frobenius squared cycles the diagonal coordinates simultaneously, so the missing pairs form one cyclic matching. If the leading coefficients agree, K−U is linear or constant, and a present diagonal gives three roots, impossible. If the leading coefficients are opposite, S=U+K is linear or constant. If the diagonal is missing, the three duplicated off-diagonal sums rule this out. If the diagonal is present, the three diagonal digits force the degree-at-most-two polynomial U−S/2 to vanish identically, again impossible on off-diagonal pairs. Therefore the quadratic endpoint requires the *same* leading coefficient and the missing matching to be the diagonal. This reduced model is not intrinsically contradictory: for A, (b−a)²=a+b when a≠b, so U(T)=(T²−T)/2 and K(T)=(T²+T)/2 realize the six off-diagonal pairs over the residue field.

Before aligning U, the diagonal means the pairing on the simple disc. With source labels (o,a,b) and Frobenius adding one to o and b, its relative phase b−o is therefore the phase missing from every maximal quadratic-label child. Replaying the earlier marked blocks gives (reject, keep) = (6,3) at m=6 and (12,6) at m=5. These are necessary conditions only.

## Inputs and next check

Parmenides and Hadamard's borrowed pairs in the loose-triangle seam suggest checking the actual mate rather than an edge considered alone. In the tournament thread, signed circuits and intrinsic sign recovery distinguish a sign below a scalar deck. The direct dictionary move here is an antipodal involution on the second-digit collision pairs; its fixed digit is visible in the arithmetic even when an unsigned two-way inventory is unchanged. Fresh archive draws: [June antipodal shell partner](https://github.com/eliottcassidy2000/math/commit/a3e6b37fcfc9917b9d0dab1fd46f5fd1b434ca41) suggests using the fixed-point field of a reflection, [July three-term noncommon-root formalization](https://github.com/eliottcassidy2000/math/commit/2511b63009d05d8bcd792e6f502496fe428e73aa) suggests certifying a genuine vanishing bound before eliminating, and [November Kaprekar digit selector](https://github.com/eliottcassidy2000/math/commit/9276c04bd5b3c3046a681e0b00db2e3b6cf8794d) suggests comparing the two carries at a common digit rather than independent count vectors. Next: lift the six-point quadratic off-diagonal model one digit and couple the rational and quadratic-label children through the actual global G₄ polynomial. [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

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
const shapes={},ex={},all={},penalties={},large={},phaseMatches={};let limit=0;
for(const P of parts(0,[])){
 const banks=P.map(B=>[...config(B)]);
 function rec(k,v,x,y){if(x>4||y>4)return;if(k===banks.length){
  if([1,2,3,6].some(d=>v.filter(z=>z.d===d).length>({1:3,2:3,3:8,6:116})[d]))return;
  const s=v.reduce((a,b)=>a+(b.m===1?b.d:0),0);
  all[s]=(all[s]||0)+1;
  if(s===1){const key=v.map(p=>p.d+":"+p.m).sort().join(",");shapes[key]=(shapes[key]||0)+1;(penalties[key]??=new Set()).add(x+','+y);ex[key]??=v;if(v.every(q=>q.d===1)){const L=v.reduce((a,b)=>a.m>b.m?a:b);if(L.m<5||Math.min(...L.mark)<=0)throw Error('large labels');const z=L.mark.join('/');if(L.m<8){const simple=v.find(q=>q.m===1);const relative=i=>(src[i][0][2]-src[i][0][0]+3)%3;const phase=relative(simple.B[0]);const phases=L.B.filter(i=>src[i].length===6).map(relative);const ok=!phases.includes(phase);phaseMatches[key]??=[0,0];phaseMatches[key][Number(ok)]++;}(large[key]??=new Set()).add(z);}limit++}return
 }for(const a of banks[k])rec(k+1,[...v,a],x+a.excess[0],y+a.excess[1]);}
 rec(0,[],0,0)
}
const expected={"1:1,1:2,1:6":[6,3],"1:1,1:3,1:5":[12,6]};
if(JSON.stringify(phaseMatches)!==JSON.stringify(expected))throw Error('phase inventory');
const red=x=>(x%3+3)%3, enc=v=>v[0]+3*v[1]+9*v[2], dec=n=>[n%3,Math.floor(n/3)%3,Math.floor(n/9)%3];
const add=(a,b)=>enc(dec(a).map((x,i)=>red(x+dec(b)[i])));
const neg=a=>enc(dec(a).map(x=>red(-x)));
function mul(a,b){const x=dec(a),y=dec(b),z=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)z[i+j]+=x[i]*y[j];for(let k=4;k>=3;k--){z[k-1]+=z[k];z[k-3]+=2*z[k]}return enc(z.slice(0,3).map(red))}
const traceRoot=a=>add(add(mul(mul(a,a),a),neg(mul(a,a))),1)===0;
const A=Array.from({length:27},(_,i)=>i).filter(traceRoot), sums=new Set(), diffs=new Set();
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 if(i<=j)sums.add(add(A[i],A[j]));
 if(i!==j){const t=add(A[j],neg(A[i]));diffs.add(t);if(mul(t,t)!==add(A[i],A[j]))throw Error('off-diagonal digit model');}
}
if(A.length!==3||A.some(x=>x<3)||sums.size!==6||diffs.size!==6)throw Error('marked arithmetic');
console.log({phaseMatches,traceRoots:A,unorderedSums:sums.size,nonzeroOrderedDifferences:diffs.size});
```
