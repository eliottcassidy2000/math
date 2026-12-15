# Exact unit-wheel false positives at the sharp third-fold torsion width

The [third-fold forest theorem](https://github.com/eliottcassidy2000/math/blob/5d75c1a6ca27732a0503c4a60ea68414148c56c1/research/gilbreath-third-fold-smith-forest-sharp-prime-width.md) puts the minimum width for hidden p-torsion at 2p+3 half-gaps, attained by a tent with a one-step top pause. At **that same width and at modulus p itself**, every prime p≥5 gives residue words with all prime labels units that pass every displayed tie through fold three but not the saturated ties. The count below is exact in the slice where the initial half-gap is zero modulo p. A related asymmetric tent retains the same obstruction even after all later signs are specified.

## Two cubic tests at the minimum width

Take first-fold magnitudes f=(0,1,…,p−1,p,p,p−1,…,1,0), and integrate them with positive initial half-gap and nonnegative differences. The second-fold row is p copies of A, a zero, then p copies of B, with A=B=1 at this actual integer shape. Unit pivots remove the outer first-fold zeros and the equalities within the two second-fold runs. Closing the tent demands pA−pB=0. The [saturated equality criterion](https://github.com/eliottcassidy2000/math/blob/b8f4de4289e530fa35889e68ac7eefcbc1dcb146/research/weil_gilbreath_fold_chamber_saturated_residue_dickson_lift.md) gives A=B, whereas the displayed ties modulo p impose no relation on A,B. At fold four the adjacent middle values A,B would be compared directly, so this particular width-sharp obstruction is for a chamber marked only through fold three.

Fix an initial half-gap congruent to zero and let r be the first raw label residue. The ascent and descent each supply a complete cubic residue test. Their raw label sets are, respectively, the values over y∈F_p of
```
r + (A/3)(y³−y),       r − (B/3)(y³−y).
```
Indeed the second forward difference of (j−1)j(j−2) is 6j, and the raw second difference is twice the signed first-fold half-gap difference. Each p-step block returns its value and increment to the same modular phase; the top entry p is zero modulo p, and the repeated top entry keeps the same initial modular data for descent. The opposite signs have no effect on the value sets, because the cubic is odd.

Let m be the number of residues missing from the image of y³−y. Its image contains zero, and
```
m = (p − χ(−3))/3
```
where χ is the quadratic character. For x≠y, equality of cubic values is equivalent to x²+xy+y²=1. Counting in y, this conic has p−χ(−3) points (by the elementary quadratic character sum); its diagonal has 1+χ(3) points. Exactly 1+χ(3) cubic values have two distinct preimages: these arise from repeated roots and are distinct for p≥5. If n₂ and n₃ count values with two and three preimages respectively, the off-diagonal conic count is 2n₂+6n₃, and the image misses n₂+2n₃ values. Substitution gives the formula.

For each r≠0 the ascent passes with A=0 or exactly m nonzero choices of A: the forbidden cubic argument −3r/A ranges bijectively over F_p^×, and zero is not a missing value. The same holds for B, with the same choices by oddness. Distinct triples (r,A,B) give distinct raw words. Hence the counts in this slice are exactly
```
raw unit words         (p−1)(m+1)²
saturated unit words   (p−1)(m+1)
false positives        (p−1)m(m+1).
```
In particular at p=5 the raw count is 36 and the saturated count is 12. These are wheel counts, not the number of realized prime packets.

## The full sign word can still hide p

Use the no-pause asymmetric tent f=(0,2,4,…,2p,2p−1,…,1,0). The number of half-gaps is 3p+2. Its two second-fold magnitudes are A=2 and B=1, so the central comparison is strict. Quotienting by the unit pivot rows leaves exactly the closing equality pA−2pB. Fold three consists of zeros and one copy of A−B. Therefore every subsequent formal entry is zero or an integer multiple of A−B; any of the later equalities that holds at A=2,B=1 is already identically zero modulo the earlier displayed ties. The full chamber has the same hidden factor p.

Set A=0 mod p and B≠0 in its unsaturated wheel, with the first half-gap again zero. The ascent stays constant; the descent is two copies of the same p-phase cubic test r−(B/3)(y³−y). This gives (p−1)m unit words rejected by A=2B, even though *every* raw equality in the full chamber accepts them. The shapes themselves are positive integer half-gap shapes. The standard [conditional prime lift](https://github.com/eliottcassidy2000/math/blob/b8f4de4289e530fa35889e68ac7eefcbc1dcb146/research/weil_gilbreath_fold_chamber_saturated_residue_dickson_lift.md) can realize a feasible chamber via scaling and CRT under Dickson, but no prime hypothesis can realize one of these false-positive residue words in the specified chamber.

## Exact replay of the minimum-width slice

```js
const mod=(x,p)=>((x%p)+p)%p;
function eqs(h){
 let v=h,B=h.map((_,i)=>h.map((_,j)=>+(i===j))),E=[];
 for(let k=0;k<3&&v.length>1;k++){
  const w=[],A=[];
  for(let j=1;j<v.length;j++){
   const d=v[j]-v[j-1],q=B[j].map((x,i)=>x-B[j-1][i]);
   if(!d&&q.some(Boolean))E.push(q);
   w.push(Math.abs(d));A.push(q.map(x=>x*Math.sign(d)));
  }
  v=w;B=A;
 }
 return E;
}
for(const p of [5,7,11,13,17,19,23,29,31]){
 const f=Array.from({length:2*p+2},(_,i)=>i<=p?i:2*p+1-i);
 const h=[1];for(const x of f)h.push(h.at(-1)+x);
 const E=eqs(h),leg=Array.from({length:p-1},(_,i)=>i+1).some(i=>mod(i*i+3,p)===0)?1:-1,m=(p-leg)/3;
 let raw=0,sat=0;
 for(let A=0;A<p;A++)for(let B=0;B<p;B++){
  const g=Array.from({length:2*p+2},(_,i)=>mod(i<=p?i*A:-(i-p-1)*B,p));
  const a=[0];for(const x of g)a.push(mod(a.at(-1)+x,p));
  if(E.some(row=>mod(row.reduce((s,x,i)=>s+x*a[i],0),p)))throw Error("displayed ties");
  let x=0;const forbidden=new Set([0]);
  for(const y of a){x=mod(x+2*y,p);forbidden.add(mod(-x,p));}
  const num=p-forbidden.size;raw+=num;if(A===B)sat+=num;
 }
 if(raw!==(p-1)*(m+1)**2||sat!==(p-1)*(m+1))throw Error([p,raw,sat]);
}
```
