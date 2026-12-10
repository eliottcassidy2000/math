# Fixed cubic-moment slices of centered Pollock quintets

December 10, 2026. Fix a cube sum \(C\) and count centered integer quintets in \([-R,R]\). There are \(O_\epsilon(R^{2+\epsilon})\) of them, uniformly in \(C\); their off-diagonal equal-square collisions number \(O_\epsilon(R^{3+\epsilon})\), with **no** shared-entry or shared-pair-sum assumption. With a common pair sum and no common entry, the fixed-\(C\) bound improves to \(O_\epsilon(R^{2+\epsilon})\). This complements the [common-pair-sum integer bound](https://github.com/eliottcassidy2000/math/commit/1c431ea9044d342335752ee60b0e654902033934), which sums over cube moments. It does not give a cubic bound for all cube moments combined.

## One marked pair counts the fixed-cube shell

Write \(M\) for the square sum. Holding a pair \(u,v\) with sum \(s=u+v\) fixed, let \(x_1,x_2,x_3\) be the remaining entries, with sum \(-s\). The cube identity for three variables gives
$$
\prod_{i=1}^3(x_i+s)=\frac{C}{3}+suv.
$$
Indeed for the triple the product is \(e_3+s e_2\), and its cube sum is \(-s^3+3s e_2+3e_3\); add \(u^3+v^3=s^3-3suv\). If the product is nonzero, its size is \(O(R^3)\); signed ordered factorization gives \(O_\epsilon(R^\epsilon)\) complementary triples per pair. The formula holds integrally because a centered integer cube sum is divisible by 3.

If \(C\ne0\) and the product vanishes, \(uv(u+v)=-C/3\ne0\) gives only \(O_\epsilon(R^\epsilon)\) marked pairs, again by signed factorization. The triple must be \((-s,x,-x)\), giving \(O(R)\) choices per pair. If \(C=0\), use a same-sign nonzero pair whenever the quintet has at least three nonzero entries, making the product nonzero; the remaining quintets have at most two nonzero entries and contribute \(O(R)\). There are \(O(R^2)\) possible initial pairs. This proves the shell bound.

## One marked entry bounds concentration in the square moment

Fix an entry \(u\) and now fix both \(M\) and \(C\). For the four other entries \(y_i\), put \(z_i=4y_i+u\); then \(\sum_i z_i=0\) and
$$
\sum_i z_i^2=16M-20u^2,\qquad
\sum_i z_i^3=64C+48uM-120u^3.
$$
The latter sum is \(-3(z_1+z_2)(z_1+z_3)(z_2+z_3)\). If nonzero, each signed factorization determines the three pair sums and hence the four \(z\)'s uniquely. If zero, some pair sum vanishes and the complementary pair sum does too. The four entries are then \((a,-a,b,-b)\) up to order, and their fixed square sum gives a sum-of-two-squares bound \(O_\epsilon(R^\epsilon)\), including the zero radius. The congruence \(z_i\equiv u\bmod4\) can only decrease the count.

Thus every triple of fixed data \((u,M,C)\) belongs to only \(O_\epsilon(R^\epsilon)\) quintets. Letting \(u\) vary gives \(N_C(M)=O_\epsilon(R^{1+\epsilon})\). Since \(\sum_M N_C(M)=O_\epsilon(R^{2+\epsilon})\), it follows that \(\sum_M\binom{N_C(M)}2=O_\epsilon(R^{3+\epsilon})\). The exponents may be split between the divisor estimates.

## Jointly fixing a cube shell and a common pair-sum mark

For a fixed pair sum \(s\) there are \(O(R)\) initial marked pairs. With \(C\) fixed, the shifted-triple product above gives \(O_\epsilon(R^{1+\epsilon})\) first marked quintets, except at \(C=s=0\). To check the zero product for \(s\ne0\), its fixed pair product \(uv=-C/(3s)\) determines the unordered pair, and the triple is \((-s,x,-x)\). For \(s=0\ne C\) the product is never zero. If \(s=C=0\), every such quintet contains zero, so there is no collision without a common entry in that case.

For each first marked quintet, the common-pair-sum proof reconstructs \(O_\epsilon(R^\epsilon)\) partner quintets: its shifted triple product \(\prod_i(x_i+2s)\) must agree with the partner's, and cannot be zero without a shared entry \(-2s\); the difference-of-squares equation then reconstructs the marked pair. The zero difference would give the diagonal. Summing over \(s\) proves the joint bound. In particular this improvement does not improperly assume that all fixed-cube collisions admit a pair-sum mark.

For a concrete unmarked, nonreflected example at \(C=0\), take
$$
A=(-34,-11,-10,27,28),\qquad B=(-35,-13,-4,18,34).
$$
Both have square sum 2890; they share neither an entry nor any pair sum. Exact enumeration at \(R=35\) gives 710 centered quintets on the zero-cube shell, 224 unordered off-diagonal collisions on that shell, 40 without a common entry, and 23 without either kind of mark. These observations are finite and not an asymptotic assertion.

~~~js
function census(R) {
  const bins=new Map(); let sets=0,total=0,disjoint=0,unmarked=0;
  const pairSums=A=>new Set(A.flatMap((a,i)=>A.slice(i+1).map(b=>a+b)));
  for(let a=-R;a<=0;a++) for(let b=a;b<=R;b++)
  for(let c=b;c<=R;c++) for(let d=c;d<=R;d++) {
    const e=-a-b-c-d; if(e<d||e>R) continue;
    const A=[a,b,c,d,e];
    if(A.reduce((v,x)=>v+x**3,0)!==0) continue;
    sets++; const M=A.reduce((v,x)=>v+x*x,0), S=pairSums(A);
    const old=bins.get(M)??[];
    for(const B of old) {
      total++; if(B.some(x=>A.includes(x))) continue;
      disjoint++; if(![...pairSums(B)].some(x=>S.has(x))) unmarked++;
    }
    old.push(A); bins.set(M,old);
  }
  return [sets,total,disjoint,unmarked];
}
if(String(census(35))!=="710,224,40,23") throw Error("census mismatch");
~~~
