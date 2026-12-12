# A two-bit cube probe recovers all nonzero signals on the Paley tower

This refines [Riemann's two-scale sharpness example](https://github.com/eliottcassidy2000/math/commit/6cbd40c0147abecfc3e73515ea4bc17a03424dde). Let the outer tournament be a carousel of odd order \(a\ge3\), with each slot replaced by a depth-\(d\) lexicographic power of Paley(7). Put \(s=7^d,\ n=as\). For a marked triple let \(b\) be its common-predecessor minus common-successor count, i.e. the signed cubic trace difference divided by six.

For each \(r=7^j,\ 0\le j<d\), the exact counts of the two possible nonzero magnitude types are
\[
 \#\{|b|=r\}=2nr^2,\qquad
 \#\{|b|=2r\}=3nr(n-7r).
\]
There are no other nonzero values. In particular **modulo four detects every nonzero signed probe in this family**, even though parity alone can miss almost all. Modulo \(7^\ell\) detects exactly the terms above with \(j<\min(\ell,d)\), so a single mod-seven digit detects \(3n^2-19n\) triples, independent of tower depth for a fixed total \(n\).

## Phase of the two earliest separating vertices

The Paley(7) base has common in-neighbor count 1 for every pair and \(14\) cyclic triples. Its triple imbalance is zero on the \(21\) transitive triples, and \(\pm1\) on its cyclic triples: the two signs each occur seven times. These small base facts can be obtained from the difference set \(\{1,2,4\}\) in \(\mathbb Z/7\), or from the replay below.

For any two vertices in one depth-\(d\) inner child, set \(r\) equal to the size of one subchild of the smallest Paley module that contains both vertices. In their shared module of size \(7r\), their common predecessors consist of one whole child of size \(r\) and \((r-1)/2\) predecessors in one of the two marked subchildren. Outside that module but within the size-\(s\) child, every predecessor branch is constant on the pair, contributing \((s-7r)/2\). Thus their common predecessor count is
\[
     \frac{s-1}{2}-2r.
\]
Common successors have the same count by regularity. The formula also applies within any smaller Paley module containing the pair, by replacing \(s\) by that module's size.

Now inspect a triple at its first split. If it lies in three distinct subchildren of a Paley module of size \(7r\), the internal degree corrections of the represented subchildren cancel, and the base triple imbalance scales by \(r\). This is nonzero on the 14 base cyclic triples. There are \(n/(7r)\) such modules, each giving \(14r^3\) choices. If the first split into three distinct children occurs at the outer carousel, its imbalance is zero.

Otherwise the first split is of type two-plus-one. The regular contributions of external unmarked children cancel on the two represented slots. The pair contributes its common predecessor count (or common successor count), while the singleton contributes its ordinary inner degree with the opposite sign. The displayed pair formula makes the difference \(\pm2r\), where \(r\) is determined by the pair's **own** first split, potentially deeper than the triple's. At a size-\(7r\) module there are \(21r^2\) pairs with that first split. The third vertex is any of the \(n-7r\) vertices outside that module; it makes precisely this pair the deeper pair, and there is no double-counting. This proves the second magnitude formula.

The coefficients therefore have 2-adic valuation exactly zero or one. For the 7-adic detector, both types have valuation \(j\). By contrast any prime other than 2 or 7 detects all nonzero values already modulo that prime. The normalizing division by six is essential to the wording about modulus four.

~~~js
function check(a,d){
 const s=7**d,n=a*s,res=new Set([1,2,4]);
 function arc(i,j){
  if(i===j)return 0;
  const b=Math.floor(i/s),c=Math.floor(j/s);
  if(b!==c)return +((c-b+a)%a<=(a-1)/2);
  i%=s;j%=s;for(let q=s/7;q>=1;q/=7){
   const x=Math.floor(i/q),y=Math.floor(j/q);
   if(x!==y)return +res.has((y-x+7)%7);
   i%=q;j%=q;
  }
 }
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>arc(i,j)));
 const seen=new Map(),want=new Map();
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  let b=0;for(let v=0;v<n;v++)if(v!==i&&v!==j&&v!==k){
   const x=A[v][i]+A[v][j]+A[v][k];b+=+(x===3)-+(x===0);
  }
  if(b)seen.set(Math.abs(b),(seen.get(Math.abs(b))??0)+1);
 }
 for(let r=1;r<s;r*=7){want.set(r,2*n*r*r);want.set(2*r,3*n*r*(n-7*r));}
 if(seen.size!==want.size||[...want].some(([t,v])=>seen.get(t)!==v))throw Error(JSON.stringify([...seen]));
}
check(3,1);check(5,1);check(3,2);
~~~
