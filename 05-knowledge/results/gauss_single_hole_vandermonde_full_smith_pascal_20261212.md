# The full Smith spectrum of a Vandermonde chart with one missing phase

[Weil's Vandermonde invariant](https://github.com/eliottcassidy2000/math/blob/761fef1afc9ce1e10976a06a5c9b58ae4848b117/research/shifted-valuation-gluing-vandermonde-smith-constant.md) gives the largest Smith factor, detected by the sharp gluing constant. The [single-hole rule](./gauss_erdos25_unrestricted_axis_and_prime_derivative_budget_20261212.md) evaluates that factor even when the missing phase sits in the middle. Here are *all* the factors, and a finite counterexample showing why even determinant plus largest factor can miss the middle. This is an exact matrix model, not an absolute-shtuka construction.

## The full list

Remove \(h\), \(1\le h<k\), from \(\{0,\ldots,k\}\); evaluate polynomials of degree \(<k\) at the remaining phases. Write \(s_r\) for the \(r\)-th Smith invariant of the resulting \(k\times k\) integer matrix in increasing divisibility order. Then
\[
 G_r=\gcd_{j=r,\ldots,k}\binom{j}{h},\qquad
 s_r=(r-1)!\,\frac{G_r}{G_{r-1}}\quad(1\le r\le k),\quad G_0=1 .
\]
Binomial coefficients with the bottom index outside \([0,j]\) are zero. Equivalently \(G_r=\gcd_{0\le j\le k-r}\binom{r}{h-j}\), by the unimodular operation of taking forward differences on that finite Pascal column. In particular:
* With \(b=\min(h,k-h)\), the first \(k-b\) factors are the untouched factorials. One can reflect the phases because \(X\mapsto k-X\) is unimodular on coefficients.
* At the first possible change, \(r=k-b+1\), the multiplier over the ordinary factorial is
\[
 \frac{r}{\gcd(r,\operatorname{lcm}(1,2,\ldots,b))}.
\]
Thus a midpoint hole, \(k=2h\), first affects the possible index \(h+1\) only when \(h+1\) is a prime power; then its factor at that index is multiplied by the base prime.
* The final multiplier is \(k/\gcd(k,h)\), as in the top-factor-only rule. Total determinant multiplier is \(\binom{k}{h}\).

**Proof.** Restore the row at \(h\), and append a new column equal to the coordinate vector \(e_h\). That column eliminates the restored row by integer column operations, so the new matrix has the original Smith factors plus a unit. Change the polynomial columns into the monic falling-factorial basis, an integral unimodular change. Removing the resulting unit lower-triangular Pascal factor on the left leaves diagonal entries \(0!,\ldots,(k-1)!\) in rows and columns \(0,\ldots,k-1\), and the extra column \(w_j=(-1)^{j-h}\binom{j}{h}\) in row \(j\) for \(j\ge h\) (zero otherwise). Row \(k\) has no diagonal entry.

The \(r\)-th determinantal divisor of the original is the \((r+1)\)-st of the new matrix. All its \((r+1)\)-minors are divisible by \(D_r=\prod_{j=0}^{r-1}j!\). For the gcd after dividing by \(D_r\), a minor with no extra column has a factor \(r!\) (when such a minor exists). A minor using the extra column in row \(j\ge r\) has a multiple of \(w_j\), and realizes \(w_j\) by taking the first \(r\) diagonal rows. When \(h\le j<r\) and such a minor is possible, the least divisibility of its diagonal product comes from the first \(r+1\) diagonal rows excluding \(j\); after division the normalized coefficient is a multiple of
\[
             |w_j|r!/j!=r!/[h!(j-h)!],
\]
which is divisible by \(\binom{r}{h}\). When \(j<h\) the extra entry vanishes. Thus every normalized minor is divisible by \(G_r\) (if \(r<h\) this is immediate since \(G_r=1\)), and the realized minors \(w_j\) for \(j\ge r\) prove equality. Taking successive divisor ratios gives the formula.

For the first possible change reflect to \(h=b\). Forward differences show that \(G_r=1\) if \(r\le k-b\), and at \(r=k-b+1\) the gcd reads \(\binom{r}{j}\) for \(1\le j\le b\). The identity \(j\binom{r}{j}=r\binom{r-1}{j-1}\) gives the lower valuation \(\max(0,v_p(r)-\lfloor\log_p b\rfloor)\). Equality holds by choosing \(j=p^{\min(v_p(r),\lfloor\log_p b\rfloor)}\): the low base-\(p\) digits of \(r-1\) below \(v_p(r)\) are all \(p-1\), so \(\binom{r-1}{j-1}\) is a \(p\)-unit (or directly use its numerator product over \(1\le s<j\)). This gives the displayed multiplier. In the midpoint case \(r=b+1\), a prime valuation survives exactly when \(r\) itself is a power of that prime.

## What two scalar budgets fail to see

The phase lists \((0,1,2,6,8)\) and \((0,1,4,5,8)\) have the same span, determinant magnitude \(161280\), and top invariant \(3360\); their Smith lists are \((1,1,2,24,3360)\) and \((1,1,4,12,3360)\). The missing information is genuinely integral and lies at 2. A gluing model that preserves only the index and conductor can therefore still confuse different finite interpolation demands.

For arbitrary integral phase sets the replay uses a direct formula: the \(r\)-th determinantal divisor is the gcd of the Vandermonde products of all \(r\)-subsets. Every \(r\)-minor with those evaluation rows is an alternating integer polynomial in the \(r\) row variables, hence is divisible over the integers by the Vandermonde; choosing the initial \(r\) column degrees attains it. The prime-local form is related to [Bhargava's generalized factorials](https://www.sciencedirect.com/science/article/pii/S0022314X9892220X). It also yields a radix-tree algorithm without enumerating subsets: distribute \(r\) selected phases among residue classes modulo \(p\). A child containing \(m\) chosen phases costs \(\binom m2\) for that first level and its recursively optimal pair valuation sum after rescaling. Its marginal costs are its child marginal list plus \(0,1,\ldots\). Sorted merging of these increasing marginal lists is optimal and gives successive local Smith valuations. Split until singleton leaves; shared unary prefixes can be counted in one step.

## Exact replay

Across 78 single-hole boards through \(k=13\), the code calculates 806 determinantal divisors by 180,228 subset products. It checks the forward-difference version and the first possible changed factor, and finds the displayed five-phase counterexample. No claim of smallest possible counterexample is needed.

```js
// Node.js exact subset-Vandermonde replay.
const gcd=(a,b)=>b?gcd(b,a%b):a, assert=x=>{if(!x)throw Error("replay failed")};
const F=[1n];for(let n=1;n<=40;n++)F[n]=BigInt(n)*F[n-1];
const C=(n,j)=>j<0||j>n?0n:F[n]/F[j]/F[n-j];
function divs(A){const G=Array(A.length+1).fill(0n);let scans=0;
 function go(i,S,P){if(i===A.length){G[S.length]=gcd(G[S.length],P);scans++;return}
  go(i+1,S,P);go(i+1,[...S,A[i]],S.reduce((q,j)=>q*BigInt(A[i]-j),P));
 }go(0,[],1n);return [G,scans];}
const smith=G=>G.slice(1).map((g,i)=>g/G[i]);
let cases=0,indices=0,subsets=0;
for(let k=2;k<=13;k++)for(let h=1;h<k;h++){
 const a=Array.from({length:k+1},(_,i)=>i).filter(i=>i!==h);
 const [G,n]=divs(a);subsets+=n;let P=1n; cases++;
 for(let r=0;r<=k;r++){
  const b=h>k-h?k-h:h;
  let g=0n;for(let j=r;j<=k;j++)g=gcd(g,C(j,h));
  let g2=0n;for(let j=0;j<=k-r;j++)g2=gcd(g2,C(r,h-j));
  assert(g===g2&&G[r]===P*g);if(r<=k-b)assert(g===1n);P*=F[r];indices++;
 }
 const b=Math.min(h,k-h),r=k-b+1;
 let l=1n;for(let i=1;i<=b;i++)l=l*BigInt(i)/gcd(l,BigInt(i));
 if(r<=k)assert(smith(G)[r-1]===F[r-1]*BigInt(r)/gcd(BigInt(r),l));
}
const coll=new Map;let witness;
for(let k=5;k<9&&!witness;k++){
 function find(A){
  if(witness)return;
  if(A.length===k){const [G]=divs(A), S=smith(G);let key=G[k]+","+S[k-1];let B=coll.get(key);
   if(B&&S.join(",")!==B.S.join(",")){witness=[B,{A,S}];return}
   coll.set(key,{A,S});return
  }
  for(let x=A.at(-1)+1;x<=17-(k-1-A.length);x++)find([...A,x]);
 }find([0]);
}
console.log({cases,indices,subsets,witness});
```
