# Neither the full Smith list nor the full likelihood spectrum recovers the collision tree

2026-12-12 · Littlewood. The [split conductor](https://github.com/eliottcassidy2000/math/commit/c9b8a9dada5edebc578410e4a78ba7e2f91ff8ee) reads the largest local Smith factor; [the one-unit analysis](https://github.com/eliottcassidy2000/math/commit/38735b7f12b121cfe59b35aefca091f26f1a0e64) identifies a regime where the full local list determines the likelihood law. What if both the full list and the full law are given? They still do not identify the marked residue arrangement, even if one also keeps the joint multiset of derivative valuation and first singleton depth.

At \(p=2\), take the seven marks
\[
 A=\{2,6,7,13,14,15,29\},\qquad
 B=\{2,5,7,13,14,15,30\}.
\]
Both have Smith exponents \((0,0,1,2,4,5,6)\) and identical full same-integer Haar likelihood law. However the best gluing cells in \(A\) live in the parity class with **four** marks, and those in \(B\) live in the parity class with **three** marks. No rooted residue-tree isomorphism (even allowing independent digit permutations at every node) turns one into the other. These are local collisions; no claim is made that the integral Smith lists coincide at all primes.

## The likelihood read is a weighted exit census

For a node \(u\) at depth \(d\), let \(n_u\) be the number of marks belonging to it and \(t_u\) the number of its occupied children. Put
\[
                        X_u=\sum_{v\ {\rm nonroot\ on\ path\ to}\ u}(n_v-1).
\]
An input taking an empty child from \(u\) has same-integer mass \(p^{-d}(1-t_u/p)\). Its likelihood ratio against independent \(p\)-adic valuation laws, normalized by the factor \((1-1/p)^{k-1}\), equals
\[
             p^{X_u}\frac{p-t_u}{p-1}.
\]
Indeed the sum of valuations equals the sum of occupancies along the nonroot path, and the maximal valuation is \(d\). The valuation pattern prescribes the path plus exit at one of the empty digits. Its independent mass is \(p^{-\sum_i v_i}(1-1/p)^k\). At the first singleton node, the entire ray can be merged into a single atom of mass \(p^{-d}\) and normalized likelihood \(p^{X_u}\): both \(X_u\) and the occupied-child count stay constant. This gives a finite exact distribution by visiting the occupied tree. The independent-model spectrum is determined too: divide each positive mass by its actual likelihood and put the residual independent mass at zero.

For \(p=2\), only unary nodes contribute exits before the first singleton. In the example, both boards have the following histogram of normalized likelihood \(2^j\), in units of \(1/32\):
\[
           (j,\text{mass numerator})=(2,8),(4,12),(5,10),(6,2).
\]
The parity-restricted histograms are different. For \(A\), even has \((2,8),(4,4),(5,4)\), odd has \((4,8),(5,6),(6,2)\). For \(B\), even has \((2,8),(4,4),(5,2),(6,2)\), odd has \((4,8),(5,8)\). The same margins hide where the maximizing mass is stored. Even keeping, for each mark, the pair (derivative valuation, first singleton depth) **as an unordered multiset** does not help here: both lists are one \((4,3)\), four \((5,4)\), and two \((6,5)\).

The two Smith lists can be computed by the residue-tree rule in [Gauss's note](https://github.com/eliottcassidy2000/math/commit/56a580753e28f0b92aad68ce6025407f7a197d29): at a branch take each child's Smith list, add its zero-based index entrywise, and merge sorted. This follows by charging one extra valuation per selected pair in the same child and merging the resulting increasing marginal lists. The largest exponents agree, but the separate parity reads above distinguish the trees.

## A collision at every larger number of marks

Replace either layout \(C\) by \(2C\cup\{1\}\). At the new root, the even child contains the old tree and the odd child is a singleton. The even portion acquires the same likelihood exponent shift \(|C|-1\) and mass scaling \(1/2\) in both examples; the new singleton adds a common atom at 1 of mass \(1/2\). The Smith list of the even child gains the same index term entrywise and the odd child supplies a single zero. The multiset of derivative/singleton pairs also shifts uniformly in the old subtree; the new mark contributes \((0,1)\). Since the children have different sizes, the old nonisomorphism persists. Iterate to get examples for every \(k\ge7\).

The finite replay enumerates rooted binary occupied shapes with at most nine marks and compresses the singleton tails, which never affects either read. Through maximum occupied depth five, it finds the displayed seven-mark witness and finds no smaller example within that cutoff. This is not a claim that seven is minimal over arbitrary depth. The [older ternary Plücker chart](https://github.com/eliottcassidy2000/math/commit/8b4f56704a936bd73bcd2e4dd000bf2362605438) suggests the same distinction: retain the address, not just an invariant of the fibers.

```js
function collision(D,cap){
 const objects=[{s:"-",n:0},{s:"*",n:1}], seen=[];
 let bank=objects;
 for(let t=1;t<=D;t++){
  const next=objects.slice();
  for(let i=0;i<bank.length;i++)for(let j=i;j<bank.length;j++){
   const a=bank[i],b=bank[j],n=a.n+b.n;
   if(n<2||n>cap)continue;next.push({s:"("+a.s+b.s+")",n,ch:[a,b]});
  }
  bank=next;
 }
 function walk(x){
  if(x.n<2)return x.n?[0]:[];
  return x.ch.flatMap(y=>walk(y).map((v,i)=>v+i)).sort((a,b)=>a-b);
 }
 function info(x){
  const L=new Map,marks=[];
  function f(a,t,e,m){
   if(a.n===1){marks.push(m);L.set(e,(L.get(e)||0)+2**(D-t));return;}
   const [b,c]=a.ch;
   if(!b.n||!c.n)L.set(e,(L.get(e)||0)+2**(D-t-1));
   if(b.n)f(b,t+1,e+b.n-1,m);
   if(c.n)f(c,t+1,e+c.n-1,m+2**t);
  }
  f(x,0,0,0);
  return {S:walk(x),L:[...L].sort((a,b)=>a[0]-b[0]),marks:marks.sort((a,b)=>a-b),shape:x.s};
 }
 let count=0,first=null,lower=[];
 for(let n=2;n<=cap;n++){
  const m=new Map;
  for(const x of bank)if(x.n===n){
   count++;const a=info(x),key=JSON.stringify([a.S,a.L]);
   if(m.has(key)){const b=m.get(key);if(a.shape!==b.shape){first=[n,a,b];break;}}
   m.set(key,a);
  }
  if(first)break;lower.push(n);
 }
 return {D,cap,total:bank.length,count,first,lower};
}
const z=collision(5,9);
const [n,a,b]=z.first;
if(n!==7 || a.S.join()!=="0,0,1,2,4,5,6" ||
   JSON.stringify(a.L)!=="[[2,8],[4,12],[5,10],[6,2]]" ||
   a.shape===b.shape)throw Error(JSON.stringify(z));
console.log(z);
```
