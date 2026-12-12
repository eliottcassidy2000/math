# Exact Smith factors of the raw indexed tournament path-mask bank

This extends [the normalized and packing-lattice discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797066046478219). Do not divide any measured count by a factorial. Use **all** indexed adjacency-mask counts on order \(n\), subtracting the transitive baseline. Parameterize the input by counts of disjoint odd-cycle packings, with unused vertices written as singleton parts. Thus the columns are odd partitions \(\lambda\ne1^n\) of \(n\). Write \(c(\lambda)\) for the number of nontrivial parts and \(g(\lambda)=\prod_j m_j(\lambda)!\).

**Raw Smith theorem.** At 2 the multiset of elementary-divisor exponents is exactly the multiset of \(c(\lambda)\). At every odd prime \(p\) it is exactly the multiset of \(v_p(g(\lambda))\). Sort these multisets prime by prime to obtain the integer invariant factors. In particular, the factorial precision loss seen on single equal-block reads disappears at 2 in the whole raw bank, with no divisions of data; even-size blocks are essential to the proof. At odd primes the factorial losses instead survive, and the extra even-size block reads cannot remove them.

## Matrix model

First pass from exact masks to forced-forward masks by Boolean zeta transform, which is integral unimodular. Two ordered compositions with the same size partition give identical rows; keep one representative for each partition \(\mu\), odd or even. For a packing of type \(\lambda\), assign each cycle and each remaining singleton to one labeled block in \(\mu\), contributing its full size to that block. The count of those assignments is
\[
 a_{\mu,\lambda}=[x_1^{\mu_1}\cdots x_t^{\mu_t}]\,\prod_{j\in\lambda}\left(\sum_i x_i^j\right).
\]
By the [directed odd-cycle expansion of Grinberg and Stanley](https://arxiv.org/abs/2307.05569) the raw coefficient matrix has entries \(2^{c(\lambda)}a_{\mu,\lambda}\). In symmetric-function language \(a_{\mu,\lambda}\) is the coefficient of \(m_\mu\) in the power sum \(p_\lambda\), or \(\langle h_\mu,p_\lambda\rangle\) in the Hall pairing. For the latter characterization one can declare the power sums orthogonal with squared norm \(z_\lambda=\prod_j j^{m_j}m_j!\) and expand \(H(t)=\sum h_i t^i=\exp(\sum_j p_jt^j/j)\); the factors \(z_\lambda\) count the same labeled assignments.

## The prime 2

The odd-indexed power sums are algebraically independent modulo 2. In the polynomial ring on \(h_1,h_2,\ldots\), Newton's identities give \(p_j=jh_j\) plus terms of smaller generator index. For odd \(j\), this is a monic triangular generator change modulo 2, retaining the even \(h_j\) as the other generators. Thus their distinct monomials \(p_\lambda\), with \(\lambda\) odd, are linearly independent modulo 2. The unweighted columns of \(a\) are these monomial coefficient vectors, hence have a unit maximal minor over \(\mathbb Z_{(2)}\). The matrix is split as an inclusion and local row operations bring it to the identity above zeros. Reinstating the column multipliers gives exactly the powers \(2^{c(\lambda)}\).

## The odd primes

Over \(\mathbb Z_{(p)}\) for odd \(p\), define the odd projection on symmetric functions by
\[
 \pi H(t)=\sqrt{H(t)/H(-t)},\qquad \pi p_{2j}=0,\quad \pi p_{2j+1}=p_{2j+1}.
\]
The square root with constant term 1 is integral locally: recursively solve each coefficient by dividing by 2. This projection is self-adjoint for the displayed orthogonal pairing on power sums. Its coefficients \(h_i'=\pi h_i\) obey \(H'(t)H'(-t)=1\), so each even \(h_i'\) is an integral-local polynomial in the odd ones, by again dividing by 2. For the odd columns \(\lambda\), one can therefore replace an arbitrary row \(\langle h_\mu,p_\lambda\rangle\) by its projection, then express it as a local-linear combination of rows indexed by odd \(\mu\). This proves that no extra non-odd row changes the local matrix equivalence.

For odd rows, factor out \(g(\mu)\). The remaining matrix counts assignments to unordered equal-size blocks, is triangular in the partition refinement order, and has diagonal one: at equal partition the atoms must go into blocks singly. The all-singletons row vanishes after removing the baseline column. On the remaining square matrix the triangular factor is unimodular, and the column factors \(2^{c(\lambda)}\) are units locally. The odd-prime Smith factors are exactly those of the row-factor diagonal, as claimed.

## Replay

The code constructs raw assignment matrices without symmetric-function software and checks the local Smith exponents at 2, 3, 5, 7 for orders 3 through 11.

```js

function parts(n,c=n){if(!n)return [[]];let out=[];for(let j=Math.min(c,n);j;j--)for(const a of parts(n-j,j))out.push([j,...a]);return out;}
function C(l,m){
 let a=[...m];
 function walk(i){if(i===l.length)return 1n;let s=0n;for(let j=0;j<a.length;j++)if(a[j]>=l[i]){a[j]-=l[i];s+=walk(i+1);a[j]+=l[i];}return s;}
 return walk(0);
}
function fac(n){let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z;}
function g(l){let a=new Map;for(const v of l)a.set(v,1+(a.get(v)||0));return [...a.values()].reduce((x,n)=>x*fac(n),1n);}
function snf(M,p){
 p=BigInt(p);const k=15,Q=p**BigInt(k);const mod=n=>(n%Q+Q)%Q;
 const v=n=>{if(!n)return k;let i=0;while(n%p===0n)n/=p,i++;return i;};
 const inv=(a)=>{let r=Q,s=a,j=0n,h=1n;while(s){const t=r/s;[r,s]=[s,r-t*s];[j,h]=[h,j-t*h];}return mod(j);};
 const A=M.map(r=>r.map(mod)), out=[];
 for(let k=0;k<A[0].length;k++){
  let best=Infinity,ii,jj;
  for(let i=k;i<A.length;i++)for(let j=k;j<A[0].length;j++)if(v(A[i][j])<best){best=v(A[i][j]);ii=i;jj=j;}
  if(best===15)throw Error("overflow");out.push(best);
  [A[k],A[ii]]=[A[ii],A[k]];for(const r of A)[r[k],r[jj]]=[r[jj],r[k]];
  const d=p**BigInt(best),u=inv(A[k][k]/d);
  for(let i=k+1;i<A.length;i++){const z=mod(A[i][k]/d*u);for(let j=k+1;j<A[0].length;j++)A[i][j]=mod(A[i][j]-z*A[k][j]);A[i][k]=0n;}
 }
 return out;
}
let tests=0;
for(let n=3;n<=11;n++){
 const rows=parts(n),cols=rows.filter(l=>l[0]>1&&l.every(j=>j%2)),c=l=>l.filter(j=>j>1).length;
 const A=rows.map(m=>cols.map(l=>2n**BigInt(c(l))*C(l,m)));
 for(const p of [2,3,5,7]){
  const v=n=>{let i=0;while(n%BigInt(p)===0n)n/=BigInt(p),i++;return i;};
  const expect=cols.map(l=>p===2?c(l):v(g(l))).sort((a,b)=>a-b);
  if(String(snf(A,p))!==String(expect))throw Error([n,p]);tests++;
 }
}
console.log(tests);

```
