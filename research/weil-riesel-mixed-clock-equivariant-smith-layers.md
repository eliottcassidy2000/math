# The mixed-clock gluing remembers the deck rotation on every Smith layer

The [mixed-clock staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/b325dff4a235bd19ed76d03f4de61ded2914c31d/abstract-concepts/riesel-mixed-clock-cyclotomic-gluing-and-periodic-wall.md) gives the abelian group lost when separating all rational cyclotomic sectors. Here each p-layer is identified **as a module under the named rotation**. This gives an exact rank for every stride and power, not just at the end of a block.

Let R_d=Z[t]/(t^d−1), F_d=R_d/S_d with S_d the sum of the saturated cyclotomic summands. Fix p|d, and let d=mp^a with p∤m. For j=0,…,a−1, set n_j=d/p^(j+1). Then the layers of the p-primary part are
```
p^j F_d(p) / p^(j+1) F_d(p)  ≅  F_p[t]/(t^(n_j)−1).
```
The isomorphism respects the action of t. On the Prym integral lattice replace t^n−1 on the right by (t^n−1)/(t−1), and take two copies for a genus-two base. The second result concerns the Prym itself, not a chosen reflection factor.

## Proof before reducing mod p

Over Z_p split the prime-to-p cyclic algebra into the unramified factors for each order dividing m, as in the mixed-clock proof. In any such component let B_a=A[t_p]/(t_p^(p^a)−1). Quotienting by the **top saturated cyclotomic summand only** sends B_a to B_(a−1). The other saturated summand generators become exactly p times their predecessors, because Φ_(p^a)(t_p) reduces to p. Thus for each component the full gluing quotient is B_(a−1)/(pS_(a−1)); its mod-p layer is B_(a−1)/p, and multiplication by p identifies its p-multiple with B_(a−1)/S_(a−1). Both statements respect the prime-to-p and p-deck actions. Induction and the ordinary product decomposition recombine to the claimed `F_p[C_(n_j)]` modules.

For the Prym, the integral homology is the kernel of push-forward on the free rational homology inside the full lattice. In the base marking the two trivial handle directions push injectively, and in each regular direction push-forward is the augmentation. Thus take the augmentation ideal of R_d twice. Multiplication by t−1 identifies one such ideal with Z[t]/((t^d−1)/(t−1)). Only the trivial prime-to-p component changes in the preceding proof. In that component put N_a=(t_p^(p^a)−1)/(t_p−1). The top generator is N_(a−1), so killing its ideal changes A[t_p]/N_a to A[t_p]/N_(a−1). Again the other generators acquire precisely p, including the base case N_0=1. When recombined, the trivial-character Jordan block is shorter by one and every other block is unchanged, yielding exactly the quotient by the norm polynomial over F_p.

## Rank and retained order

On a regular layer, write n_j=mℓ, ℓ=p^(a−j−1). For any k,b≥1,
```
rank (t^k−1)^b = n_j − gcd(m,k) min(ℓ, b p^v_p(k)).
```
Indeed there are gcd(m,k) roots of the prime-to-p factor where the operator vanishes, each with vanishing order p^v_p(k), and every regular block has length ℓ. In the Prym layer subtract one more from this rank iff b p^v_p(k)<ℓ, since just the trivial-root block shortens; then double for the surface. At d=45, the mod-3 Smith layers have orders **15 and 5** as named rotations, and the mod-5 layer has order 9. The rank of `t^5−1` on the two regular mod-3 layers is 10 and 0 per copy, not just an abstract list of Smith sizes.

On the full finite gluing quotient the deck action has exact order d if d has at least two prime factors, and d/p if d is a prime power. The upper bound follows already from B_(a−1)/(pS_(a−1)), whose rotation order divides d/p at p. The lower bound is achieved in its first mod-p layer, so take the least common multiple over p. In particular the intact obstruction group, with its action retained, can remember the whole mixed deck order even where rational separation would erase all of it.

The [nonprimitive Prym seam](https://github.com/eliottcassidy2000/math/blob/52db0a46b3422b586ecfaebce0468cc597ec076a/research/nemenyi-riesel-odd-deck-fixed-components-and-integral-clock.md) is about fixed components in an abelian variety rather than ranks on a Smith layer, so the two tests record different information. The [balanced Pascal seam](https://github.com/eliottcassidy2000/abstract-structures/blob/d8d30aedd884c7b2df6fd6df5f8187edcdd1c100/abstract-concepts/repeated-pascal-seam-balanced-best-baseline.md) gives a periodic binary shadow where grouping equal positions works only with the retained residue; here each quotient explicitly retains its stride action. The [fixed-base A₂ gluing test](https://github.com/eliottcassidy2000/math/blob/4867b1bb68264262c87e64ca9441e29175bdf036/research/weil-riesel-prym-polarized-symmetry-and-fixed-base-gluing.md) detects the distinct pointwise action on the 3-torsion mark, not the total order of a mixed clock. This is an integral homology calculation, not a Riesel covering or an infinite prime-bound result.

## Direct ranks on cyclic permutation matrices

```js
const gcd=(x,y)=>y?gcd(y,x%y):x;
function predicted(n,p,k,b){
 let m=n,l=1;while(m%p===0){m/=p;l*=p;}
 let v=1;while(k%p===0){k/=p;v*=p;}
 return n-gcd(m,k)*Math.min(l,b*v);
}
function brute(n,p,k,b){
 let A=Array.from({length:n},()=>Array(n).fill(0));
 for(let j=0;j<n;j++){
  let u=Array(n).fill(0);u[j]=1;
  for(let t=0;t<b;t++)u=u.map((q,i)=>(u[(i+n-k%n)%n]+p-q)%p);
  for(let i=0;i<n;i++)A[i][j]=u[i];
 }
 let h=0;
 for(let j=0;j<n;j++){
  let r=h;while(r<n&&!A[r][j])r++;if(r===n)continue;
  [A[r],A[h]]=[A[h],A[r]];let d=1;while(A[h][j]*d%p!==1)d++;
  for(let r=h+1;r<n;r++){let w=A[r][j]*d%p;if(w)for(let i=j;i<n;i++)A[r][i]=(A[r][i]+p*p-w*A[h][i])%p;}h++;
 }
 return h;
}
let count=0;
for(let n of [1,3,5,9,15,21,25,27,45])for(let p of [3,5,7])for(let k=1;k<=12;k++)for(let b=1;b<=6;b++){
 if(predicted(n,p,k,b)!==brute(n,p,k,b))throw Error([n,p,k,b]);count++;
}
if(count!==1944)throw Error(count);
```
