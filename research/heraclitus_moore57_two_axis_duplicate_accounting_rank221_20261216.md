# Two-axis duplicate accounting raises the rational double-Gewirtz rank floor to 221

This improves the [weighted 36-slot rank-199 result](https://github.com/eliottcassidy2000/math/blob/4253f06c096e81ad5e33c0bc68868080498e4fc5/research/heraclitus_moore57_weighted_stabilizer_36_orbit_rank199_20261216.md). The old estimate was weakest when many strips occurred only once. Such a row pays a high collision cost only if many **opposite-axis** strips occur twice. Counting the very same duplicate pairs from the other axis removes that weakness.

Retain the two marked Gewirtz graphs and remove the \(m\le36\) persistent blocks. The square \(0,1\) reshuffle \(E\) has \(n=56(55-m)\) rows and columns, each of weight 56. Both axes have the [two-repeat cap](https://github.com/eliottcassidy2000/math/blob/5bbfedb030b1dab62814da15a031157afa96b13e/research/moore57-double-gewirtz-stabilizer-orbits-rank-157.md); each absent star has squared agreement contribution at most [448](https://github.com/eliottcassidy2000/math/blob/f5733b82e8dc58e47e158663cfa64fa5639d8ed0/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-150.md). Let \(u,v\) be the fractions of rows and columns, respectively, that occur in duplicated pairs (count both copies). Interchange the two axes if necessary so that \(u\ge v\); the rational rank and Gram-square trace are unchanged.

## Collision mass is counted on both axes

For a row \(P\), its 56 supported columns are the ordered column addresses giving its 56 [transposed matching strips](https://github.com/eliottcassidy2000/math/blob/6d49ecdd4645eac102a4ece9e869c3164ec2668e/research/moore57-double-gewirtz-strip-stabilizers-rational-rank-99.md). Let \(d(P)\) count duplicate column pairs both of whose addresses occur in this support. The multiplicity vector of those transposed strips has squared norm \(56+2d(P)\), and \(d(P)\le28\). Conversely every identical pair of columns is supported on exactly 56 common rows. Therefore
\[
\sum_P d(P)=56\cdot\frac{nv}{2}=28nv.
\]
No assumption about how duplicate pairs are distributed among stars is made.

## Price each row with the right stabilizer

Normalize the 56 transpose maps by one of them. If \(P\) occurs once, they lie in the point stabilizer of order 1440 with orbits of lengths 1, 10, 45. The agreement kernel on the 45-orbit is \(D_{g,h}=\#\{j:g(j)=h(j)\}\) there. Its weighted quadratic form is the sum of the squared intersections over those 45 stars. Exact replay shows its nonnegative-entry graph is connected, its row sum is 1440, and it is annihilated by \(z(z-90)(z-144)(z-160)(z-1440)\). Therefore the unique constant direction has eigenvalue 1440 and the complement has operator norm at most 160. The contribution from these 45 stars is at most
\[
56^2+160(56+2d(P)-56^2/1440).
\]
Add \(56^2\) for the present star and \(10\cdot448\) for the remaining absent stars. The squared Gram row is at most \(19364+320d(P)\), hence at most \(24292+144d(P)\) by \(d(P)\le28\).

If \(P\) occurs twice, the earlier 36-orbit bound gives its contribution at most \(72\|w\|^2+56^2\), keeping both component constants. Together with \(2\cdot56^2\) and \(18\cdot448\) from the other stars, this gives at most \(21504+144d(P)\) for the squared Gram row. The coefficient \(144\) is now shared with the singleton estimate.

Averaging and using the duplicate identity gives
\[
\frac1n\operatorname{tr}((EE^{T})^2)\le
24292-2788u+4032v \le 24292+1244u\le25536 .
\]
Center away the eigenline of eigenvalue \(56^2\), then apply Cauchy–Schwarz to the remaining eigenvalues. The full reshuffle rank is at least
\[
m+1+\left\lceil\frac{(56n-56^2)^2}{25536n-56^4}\right\rceil \ge \mathbf{221}.
\]
The arithmetic minimum for \(m\le35\) is 226, so ranks 221–225 would require 36 persistent colors. This has no assumption that all strips repeat; the one-axis estimate reached 221 only under that extra condition. Both Gewirtz marks are still essential to this proof. The separate all-field bound and unrestricted Moore-57 existence are unchanged.

## Exact kernel replay

Use the pinned degree-56 GAP generators from the earlier marked computation. The kernel is invariant under simultaneous left multiplication, so checking the annihilator on the identity column verifies the whole matrix. The 36-orbit replay is in the earlier paper.

```js
const generators=["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const id=Array.from({length:56},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[],seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++)for(const g of gens)add(all[i].map(v=>g[v]));
if(all.length!==80640)throw Error("group size");


const H=all.filter(g=>g[0]===0);
const U=new Set(id), orbits=[];
for(const i of U){
 const O=[...new Set(H.map(g=>g[i]))];orbits.push(O);
 for(const j of O)U.delete(j);
}
if(H.length!==1440||orbits.map(o=>o.length).sort((a,b)=>a-b).join()!=="1,10,45")
 throw Error("point stabilizer");
const O=orbits.find(o=>o.length===45);
const D=H.map(g=>Uint8Array.from(H,h=>{let d=0;for(const i of O)d+=g[i]===h[i];return d;}));
if(D.some(r=>r.reduce((a,b)=>a+b,0)!==1440))throw Error("row sums");
const ei=H.findIndex(g=>g.every((x,i)=>x===i));
const hit=new Set([ei]);
for(const i of hit)for(let j=0;j<H.length;j++)if(D[i][j])hit.add(j);
if(hit.size!==1440)throw Error("not connected");
let v=H.map((_,j)=>BigInt(j===ei));
for(const k of [0n,90n,144n,160n,1440n])
 v=D.map((r,j)=>r.reduce((s,x,i)=>x?s+BigInt(x)*v[i]:s,0n)-k*v[j]);
if(v.some(Boolean))throw Error("annihilator");
function r(m){
 let n=56n*BigInt(55-m), x=(56n*n-56n**2n)**2n,y=25536n*n-56n**4n;
 return m+1+Number((x+y-1n)/y);
}
if(Math.min(...id.slice(0,37).map(r))!==221||Math.min(...id.slice(0,36).map(r))!==226)
 throw Error("rank floors");

```
