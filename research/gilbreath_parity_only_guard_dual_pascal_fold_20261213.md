# The cheapest parity-only zero guard is a pinned word in the complementary Pascal code

The [literal-zero guard result](https://github.com/eliottcassidy2000/math/commit/427d7274767289bacd745324c9956fb39f01bc56) tests a pair of opposite pins and, separately, an unrestricted integer box. The [common projection problem](https://github.com/eliottcassidy2000/abstract-structures/commit/e2401fc33031c5d00e8c8cee6442c20e0d5e16f3) fixes parity and attacks the window polynomials. Here the objective is to eliminate the entire family of parity bands of lengths at most H by contradiction among the literal parities. This is a sufficient guard, not necessarily an optimal integer guard.

## Duality and the weighted guard

Let 1≤H≤P=2^m. Write C(P,H) for parity tapes spanned by the first H Newton columns, indexed by P residues. By Lucas, column j is the product X^j of the binary index digits in mask j. The columns are independent by triangular evaluation, and parity tapes extend periodically modulo P.

Fix a literal one at residue s. A zero at another physical site of that residue contradicts the pin immediately. Otherwise, keep the cheapest allowed zero representative at each other residue. A selected zero set Z eliminates every tape in C(P,H) if and only if evaluation row s lies in the span of the evaluation rows at Z: if it is not in that span, a separating linear functional gives a feasible tape with value one at s and zero on Z. Over the binary field, a certificate is therefore a dual word with bit one at s supported on Z∪{s}.

**The dual is C(P,P−H).** The sum of two column products over the cube vanishes unless the two masks together cover every digit. If a<H and b<P−H, then a+b≤P−2, which makes coverage impossible. The dimensions add to P. Apply the [weighted Pascal fold](https://github.com/eliottcassidy2000/math/commit/b9605fe81efed0dd91fd434e9a61fa6a5d9a6195) to this complementary cutoff: at s force bit one for cost zero, and at other residues charge the cheapest allowed physical zero when a bit is one, infinity if no site is allowed. Bit zero has no cost except at s. This solves the weighted, restricted problem in O(P) scalar operations after gathering the residue costs. Compare the cheapest direct alias separately.

## Sharp full-residue formula

With every other residue available at unit cost and no same-residue alias, the exact number of zeros is

    P / 2^floor(log₂(P−H)) − 1       if H<P,

and no parity-only guard exists if H=P. Put J=P−H and d=floor(log₂ J). A nonzero dual polynomial has degree at most d and support at least 2^(m−d). To prove the support bound, write f=f₀+x f₁ and induct. When f₁ is nonzero, each of its nonzeros contributes at least one nonzero of f and f₁ has degree at most d−1. When f₁ is zero, the support doubles. The indicator of matching the low d bits of the pin attains the bound: its polynomial indices are at most 2^d−1<J. Pin zeros at the other residues of that subcube.

For P=8, H=5 requires three zeros (the other residues of the same parity as the pin), while H=7 requires seven. At width Q+1 in the unrestricted dyadic example, the even apex may have parity length through H=Q. The pin at site 1 has no second site equivalent to 1 modulo Q. Hence **no number of other zeros can eliminate those bands by parity alone**. The known integer guard is working via the literal heights, not an unnoticed parity contradiction.

## Prime-field extension for linear clocks

For P=p^m, p prime, take base-p digit monomials in lex order, equivalently products of digit binomial polynomials, since those have triangular change of basis. The same dual identity holds: when a+b≤P−2, some digit-degree sum is below p−1, so summing that variable over F_p gives zero (including a constant since p=0). If J=P−H>0, the exact complete-residue guard cost is

    min_(0≤j<J) product_i (p−j_i) − 1.

Indeed for a nonzero polynomial whose leading digit monomial is j, induct on the most significant digit variable. Its degree there is j_i; the leading coefficient is nonzero on at least the product of the lower-coordinate factors many lower inputs. Each resulting univariate polynomial has at least p−j_i nonzeros. For equality choose a product of factors with j_i roots in coordinate i, omitting the pinned digit as a root; all monomial indices are at most j. Normalize its value at the pin. This handles a linear digit clock, not separately chosen odd-prime comparison signs for literal differences.

## Replay

```js
const check=(x)=>{if(!x)throw Error("dual weight")};
for(const [p,m] of [[2,4],[3,2]]){
 const P=p**m,digits=(x)=>Array.from({length:m},(_,i)=>Math.floor(x/p**i)%p);
 const mon=Array.from({length:P},(_,j)=>Array.from({length:P},(_,i)=>
  digits(j).reduce((q,a,k)=>q*digits(i)[k]**a,1)%p));
 const best=Array(P).fill(Infinity);
 for(let J=1;J<P;J++){
  for(let v=p**(J-1);v<p**J;v++){
   const f=Array(P).fill(0);let q=v;
   for(let j=0;j<J;j++){for(let i=0;i<P;i++)f[i]=(f[i]+q%p*mon[j][i])%p;q=Math.floor(q/p);}
   const w=f.filter(Boolean).length;
   for(let i=0;i<P;i++)if(f[i])best[i]=Math.min(best[i],w);
  }
  const expected=Math.min(...Array.from({length:J},(_,j)=>digits(j).reduce((q,a)=>q*(p-a),1)));
  check(best.every(x=>x===expected));
  if(p===2)check(expected===P/2**Math.floor(Math.log2(J)));
  for(let i=0;i<P-J;i++)for(let j=0;j<J;j++)
    check(mon[i].reduce((s,x,k)=>s+x*mon[j][k],0)%p===0);
 }
}

```
