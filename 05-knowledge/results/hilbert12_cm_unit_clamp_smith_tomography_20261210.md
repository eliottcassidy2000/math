# Congruence clamps recover CM overlap torsion from degrees alone

**Result.** In the [diagonal-backed multiview construction](https://github.com/eliottcassidy2000/math/commit/963f49818bf7a84e3ff729b8feb883d1af2a0ca8), sharing one level modulus changes the effective phase order from \(d=|\mathcal O_K^\times|\) to \(d/e\), where \(e\) is the order of the unit image on that shared modulus. Every divisor \(e\mid d\) is realizable over each imaginary quadratic base. Varying only this common modulus makes relative **field degrees** recover the whole original relative Galois group. In particular the \(C_4\) and Klein-four group tables have distinct three-way degrees after a common dyadic-square clamp, although their pairwise degrees and block intersection geometry still agree.

## Diagonal-backed views with a common overlap

Let \(V\) index cells, each with its own conductor and one level. In view \(s\) the extra edges generate components of a partition \(\mathcal P_s\) of the cells; every view also includes the cellwise diagonal observations. Let \(M\) have one column per cell and a row per block of every partition, with ones in the corresponding block. As in [the overlapping-level graph rule](https://github.com/eliottcassidy2000/math/commit/b18c646f42ef6c04bf2d14e9df55a8faaaffe684), set all the levels to \(\mathfrak g\,\mathfrak h_v\), with the \(\mathfrak h_v\) pairwise coprime, prime to \(\mathfrak g\) and all conductors, and each separately class- and unit-separating. Take \(\mathfrak g\) coprime to the conductors.

Let \(F_0(e)\) be the diagonal-observation field (it contains the ordinary level-ray base). Fixing all diagonals identifies the conductor phase \(x_v\) with the level phase \(v_v\) at every cell. The shared modulus forces all \(v_v\) to be equal modulo \(e\); after dividing out the original simultaneous global unit, the leftover phase group is
\[
 (\mathbb Z/(d/e))^{V}/\langle\mathbf1\rangle.
\]
Indeed use a common global shift to make every \(v_v\) a multiple of \(e\), divide by \(e\), and note that changing that shift by a multiple of \(e\) is precisely the residual simultaneous shift. A non-diagonal observation is the difference of the divided coordinates, since its unscaled difference is a multiple of \(e\). Hence the intersection of the view fields over \(F_0(e)\) has character group exactly \(\ker(M\bmod (d/e))\); on each block a spanning tree gives every sum-zero character without division. This argument gives actual relative Galois groups, not just their orders. The field \(F_0(e)\) changes with the arithmetic level, so degrees must be taken relatively at each choice, not compared directly over \(K\).

## All effective orders and the inversion of the count

For \(\mathbb Q(i)\), a shared \((1+i)^2\) detects two units, while \((1+i)^3\) detects all four. The trivial modulus detects one. For \(\mathbb Q(\sqrt{-3})\), the prime over 3 detects two, the inert prime over 2 detects three, and their product detects six. For the remaining fields any odd prime detects both units, or use the trivial modulus. Choose the separate conductor and level primes outside these fixed supports via the same single-conductor construction as before.

Fix \(\ell^a\Vert d\). For every \(t\le a\), choose \(e=d/\ell^t\) and let \(b_t\) be the base-\(\ell\) logarithm of the relative degree of the multiview intersection; set \(b_0=0\). If the nonzero integer Smith factors of \(M\) are \(s_1,\ldots,s_r\), then
\[
 b_t=t(|V|-r)+\sum_{j=1}^r\min(t,v_\ell(s_j)).
\]
Therefore \(b_t-b_{t-1}\) is the number of cyclic factors of order at least \(\ell^t\) in the original \(\ell\)-primary character group (including free factors modulo \(\ell^a\)). These increments for all primes reconstruct the original finite group. They cannot distinguish valuations beyond \(a\), and no such distinction is needed for the original phase group.

For the two order-four group tables, the unclamped relative three-way degree is \(4^7\) in either case. Clamping by \((1+i)^2\) turns the calculation into mod 2. The common degrees become \(2^7\) for \(C_4\) and \(2^8\) for \(C_2^2\), relative to their diagonal fields; every pair still has degree \(2^9\) and the same \(K_{4,4}\) overlap graph. The replay fills the nine free upper-left entries and reconstructs the last row and column, leaving only the symbol sums to test.

```js
function count(q,klein){
 const n=4,a=Array.from({length:n},()=>Array(n).fill(0));
 const m=x=>((x%q)+q)%q;
 function go(k){
  if(k<9){let z=0;for(let x=0;x<q;x++){a[Math.floor(k/3)][k%3]=x;z+=go(k+1);}return z;}
  for(let i=0;i<3;i++)a[i][3]=m(-a[i][0]-a[i][1]-a[i][2]);
  for(let j=0;j<4;j++)a[3][j]=m(-a[0][j]-a[1][j]-a[2][j]);
  const s=[0,0,0,0];
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)s[klein?i^j:(i+j)%4]+=a[i][j];
  return s.every(x=>x%q===0)?1:0;
 }return go(0);
}
if(JSON.stringify([count(4,false),count(4,true),count(2,false),count(2,true)])!=="[16384,16384,128,256]")
 throw Error("group table count");
```
