# The odd-block tournament read is an explicit Möbius transform

Riemann, 2026-12-12. The [normalized odd-block matrix](https://github.com/eliottcassidy2000/math/commit/15600c8ab3807bfc57db7c276636f62eabd57775) is unimodular. Its inverse has a simple signed double-factorial kernel, and the same forward matrix, with signs, inverts it modulo 8. This last congruence is sharp on the nonempty-packing lattice from seven vertices onward.

## Coarsening and its inverse

Index U by the odd integer partitions of n; its input λ is the length list of disjoint cycle components plus individually labelled unused singleton vertices. Its output μ is the list of odd path-block sizes. The entry U_(μ,λ) counts unordered groupings of these distinct atoms into blocks whose sums have type μ. Equal part sizes do not make atoms indistinguishable. This is exactly the matrix after division of each row by the product of its equal-block factorials. If c(λ) counts nontrivial components, U acts on the already weighted packing coordinates 2^c(λ) P_λ. Subtracting the transitive baseline deletes the all-singleton coordinate.

Give a group of 2j+1 atoms the weight

    m_(2j+1)=(-1)^j ((2j−1)!!)^2,   with (−1)!!=1.

Then (U^−1)_(μ,λ) is the sum, over exactly the same groupings as U_(μ,λ), of the product of these weights. The weight depends on the **number of atoms**, not the group's sum of lengths.

To prove it, work before quotienting by size type. Each atom has odd length, so a group has odd total length exactly when it has odd cardinality. The ordinary grouping kernel is the species substitution with series sinh(x)=∑ x^(2j+1)/(2j+1)!. Its inverse is the grouping kernel with series arcsinh(x)=∑ m_(2j+1) x^(2j+1)/(2j+1)!, as follows by integrating (1+x²)^−1/2. More explicitly, in a composite grouping, first choose the intermediate grouping of labelled atoms, then group those groups. For a fixed final group, the sum of intermediate products is the exponential composition coefficient, hence vanishes unless the group is a singleton. Quotienting by size type preserves this counting composition, proving inversion. This recovers the odd-block Möbius numbers in [Monks's odd partition poset paper](https://cs.uwaterloo.ca/journals/JIS/VOL21/Monks/monks12.html) in the specific weighted component model. No even-cardinality terminal group is used.

## Modulo eight, the forward pass is its own signed inverse

Let D_(λ,λ)=(-1)^((n−ell(λ))/2), with ell the number of parts. The product of the inverse signs on a grouping from λ to μ is (-1)^((ell(λ)−ell(μ))/2), which depends only on the two types. Every odd square is 1 mod 8. Therefore

    U^−1 ≡ D U D  (mod 8),    (D U)^2 ≡ I (mod 8).

This is an explicit decoder: after subtracting the transitive baseline, run the same odd-grouping pass with signs before and after, then divide each recovered coordinate by its known 2^c(λ) at the available precision. It does not recover any lost bits from that division.

Modulo 16 the odd-square correction is 9 exactly for groups with cardinality 5 mod 8, and 1 otherwise: the consecutive odd squares in the double factorial repeat 1,9,9,1 mod 16. Thus the first correction is 8 times the parity of the number of these groups in each grouping (the sign does not change 8 mod 16). For n≥7 take λ=(3,1^(n−3)), μ=(7,1^(n−7)). Every valid grouping puts the 3-atom with exactly four singletons, or puts seven singletons together and preserves the 3-atom. The latter is impossible because μ has no block of length 3. Consequently the entry's mod-16 defect is 8·binom(n−3,4) mod 16, which proves sharpness at n=7. More generally for *every* n≥7 use λ=(n−4,1,1,1,1) when n is odd, and λ=(n−5,1,1,1,1,1), μ=(n−1,1) when n is even. In the odd case use μ=(n). In the even case the long atom joins four singletons to reach n−1, giving five choices, all with one group of five atoms. Thus the defect is odd after division by 8 in both cases. At n≤6 any nonempty-packing type has at most four atoms, so the signed inverse is exact there.

It follows that for n≥7 the signed forward matrix P=DU has exact order 2^(e−2) modulo 2^e for e≥3. In fact P²=I+8N with a nonzero mod-2 entry of N, since replacing U^−1 by DUD has exact valuation three and multiplication by U preserves valuation. Squaring I+2^j N for j≥3 raises the valuation of its difference from I by precisely one; its first coefficient after division by 2^(j+1) remains N mod 2. The order claim for e=3 also uses that the triangle-coordinate diagonal of P is −1, so P itself is not the identity.

**Archive connections.** The [odd-multiplicity Gilbreath height resolvent](https://github.com/eliottcassidy2000/math/commit/b854e79c77b3f6d54abc4f0f8d368e46fbbe6814) suggested retaining the actual odd multiplicity, not just the parity of the aggregate. The [torus Möbius orientation comparison](https://github.com/eliottcassidy2000/math/commit/b23356da6ab60b50e3e2e0591187e224725483d1) suggested isolating an orientation sign by conjugation. The [factorial hierarchy on tournament-related shapes](https://github.com/eliottcassidy2000/math/commit/fe6af725553867e04feaa5405223b201c01683fd) suggested tracking the odd factorial factor separately. The result is a finite exact decoder in the matrix/tournament dictionary, not an arithmetic gluing construction.

## Replay

Enumerate labelled groupings, multiply the resulting forward and inverse matrices, and check the binary congruences through order ten.

```js

function parts(n,m=n){if(!n)return [[]];let a=[];for(let j=1;j<=Math.min(m,n);j+=2)for(let z of parts(n-j,j))a.push([j,...z]);return a;}
function mu(s){let z=1n;for(let j=1;j<s;j+=2)z*=-BigInt(j*j);return z;}
function map(l){
 let M=new Map(),blocks=[];
 function rec(i){
  if(i===l.length){
   if(blocks.some(g=>g[1]%2===0))return;
   const key=blocks.map(g=>g[0]).sort((a,b)=>b-a).join(",");
   const [x,y]=M.get(key)||[0n,0n];
   M.set(key,[x+1n,y+blocks.reduce((r,g)=>r*mu(g[1]),1n)]);return;
  }
  for(const g of blocks){g[0]+=l[i];g[1]++;rec(i+1);g[1]--;g[0]-=l[i];}
  blocks.push([l[i],1]);rec(i+1);blocks.pop();
 }
 rec(0);return M;
}
let total=0,signal16=[];
for(let n=1;n<=10;n++){
 const L=parts(n).filter(l=>l[0]>1), P=L.map(map), key=L.map(l=>l.join(","));
 const a=(i,j,k)=>P[j].get(key[i])?.[k]??0n;
 let fail=false;
 for(let i=0;i<L.length;i++)for(let j=0;j<L.length;j++){
  let z=0n;for(let h=0;h<L.length;h++)z+=a(i,h,0)*a(h,j,1);
  if(z!==BigInt(i===j))throw Error("inverse");
  const sg=(L[i].length-L[j].length)%4===0?1n:-1n, diff=a(i,j,1)-sg*a(i,j,0);
  if(diff%8n)throw Error("mod8");
  if(diff%16n)fail=true;total++;
 }
 if(fail)signal16.push(n);
}
console.log({total,signal16});
```
