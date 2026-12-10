# Independent quadratic Habiro repairs have no exterior-square localization obstruction (2026-12-10)

**Proved.** For \(m\ge3\) independent quadratic characters over a number field, let \(B_i\) be their degree-two permutation modules over \(k=\mathbb F_2\). For \(C=(\bigoplus_iB_i)/k\) (diagonal unit) and \(D=C\otimes C\), one has \(\Sha^1(K,D)=0\), with **no** condition on decomposition images. For positive rational quadratic labels in the ordinary dyadic arithmetic comparison, the exact local test of the [two-factor result](https://github.com/eliottcassidy2000/math/commit/0ed8f6448c6db97587996918b8e332f2d2c79d74) is thus globally exact in any independent family of at least three: the joint exponent is three iff at a finite place all local characters equal the same nonzero character with nonzero square. Otherwise it is two. This concerns the comparison algebra, not the construction of a shtuka.

## The quotient relation is a sum, not pairwise equality

In the comparison module write \(u_i\) for the fixed constant of \(B_i\) and \(v_i\) for a moving generator. The diagonal-unit quotient gives only \(\sum_i u_i=0\); it does not identify the \(u_i\) pairwise except for \(m=2\). Thus \(C=U\oplus V\) as vector spaces, with \(U\) the \((m-1)\)-dimensional span of the \(u_i\), and \(V\) spanned by the \(v_i\). Distinct \(u_i,u_j\) are independent for \(m\ge3\). The quotient group \(E=(C_2)^m\) has generators \(g_i\) each changing only \(v_i\), by addition of \(u_i\).

This distinguishes the product comparison here from the common-fixed-line shear in [the proposed exterior-square calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796929394939399). The common shear direction really does occur for two summands, so the two-factor computations are not affected.

## A cocycle trivial on the cyclic subgroups is a coboundary

Let \(f:E\to D\) be such a cocycle. Write \(N_i=g_i-1\) on \(D\). Cyclic triviality gives \(f_i=f(g_i)\in {\rm im}(N_i)\). Using the four tensor blocks in \((U\oplus V)^{\otimes2}\), this says that \(f_i\) has no \(V\otimes V\) block; its two middle blocks are of the form
\[
 u_i\otimes\sum_j r_{ij}v_j+\sum_j l_{ij}v_j\otimes u_i,\qquad r_{ii}=l_{ii}.
\]
The equality of the diagonal coefficients follows because only the same top coefficient \(v_i\otimes v_i\) creates either one. Commutativity gives \(N_j f_i=N_i f_j\). For \(i\ne j\), the coefficients of \(u_i\otimes u_j\) and \(u_j\otimes u_i\) can be compared independently. This yields \(r_{ij}=l_{ji}\) and \(l_{ij}=r_{ji}\). Therefore subtracting the coboundary of \(\sum_{i,j}r_{ij}v_i\otimes v_j\) kills all the middle blocks.

Now each \(f_i\) lies in \(U\otimes U\) and still belongs to \({\rm im}(N_i)\). Any element of that image in \(U\otimes U\) is \(u_i\otimes a_i+b_i\otimes u_i\) for some \(a_i,b_i\in U\); every nontrivial action term has \(u_i\) in at least one tensor slot. The coboundary of \(\sum_i(v_i\otimes a_i+b_i\otimes v_i)\) now kills \(f_i\) for every generator. This proves the claim, using only triviality on the coordinate cyclic subgroups.

For arithmetic \(\Sha^1\), pass to the common splitting field. A locally trivial class restricts there to a locally trivial homomorphism, which is zero by Chebotarev on its finite image. It inflates from \(E\), and Chebotarev for every \(g_i\) shows that the inflated cocycle is trivial on each of those cyclic subgroups (via injectivity of inflation in degree one). Hence the stated \(\Sha^1\) vanishes. Poitou–Tate gives injectivity of localization on \(H^2(K,D^*)\) for this \(D\). The finite unit-fiber square then vanishes everywhere whenever the exact local rule gives no surviving square, hence vanishes globally. Conversely a surviving common local square detects the joint square even with the analytic summand, as in the two-factor result. Positivity covers the real places, and evenness of every global orbit rules out exponent one.

## Arithmetic separating control and replay

Over \(\mathbb Q\) take the independent prime labels \(17,137,55897\). They are all \(1\bmod8\) and pairwise quadratic residues: \(137\equiv1\bmod17\), and \(55897\equiv1\bmod (17\cdot137)\); quadratic reciprocity supplies the reverse directions. Each ramified finite prime has only one nontrivial local label. Outside those primes and 2, all local labels are unramified and span at most one character; at 2 and infinity they are split. Thus every decomposition image is cyclic. An unrestricted exterior-square prediction would give dimension three, yet the actual \(\Sha^1\) is zero.

The replay below computes the finite group \(H^1\) kernel of restriction to **all** cyclic subgroups. It finds dimension 1 for two independent labels, 0 for three and four independent labels, and a different value, 3, for the dependent triple \(\alpha,\beta,\alpha+\beta\). The latter shows why independence cannot simply be omitted from the proof.

```js
function count(labels,q) {
const m=labels.length,n=2*m-1,b=n*n,R=Array.from({length:q},(_,i)=>1<<i);
const unit=k=>1n<<BigInt(k), parity=x=>{let p=0;while(x){p^=1;x&=x-1}return p};
const u=Array.from({length:m},(_,i)=>i<m-1?unit(i):unit(m-1)-1n);
function C(g){return Array.from({length:n},(_,i)=>i<m-1?unit(i):unit(i)^(parity(labels[i-m+1]&g)?u[i-m+1]:0n))}
function D(g){const c=C(g),t=[];for(const x of c)for(const y of c){let z=0n;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((x&unit(i))&&(y&unit(j)))z^=unit(n*i+j);t.push(z);}return t}
function apply(T,z){let y=0n;for(let j=0;j<T.length;j++)if(z&unit(j))y^=T[j];return y}
function rows(T){return Array.from({length:T.length},(_,i)=>T.reduce((s,c,j)=>c&unit(i)?s^unit(j):s,0n))}
function echelon(xs){const B=new Map();for(let z of xs){while(z){const i=z.toString(2).length-1;if(!B.has(i)){B.set(i,z);break}z^=B.get(i);}}return B;}
function nullBasis(rs,n){const P=echelon(rs),B=[];for(let k=0;k<n;k++)if(!P.has(k)){let z=unit(k);for(let j=0;j<n;j++)if(P.has(j)&&parityBig(z&P.get(j)))z^=unit(j);B.push(z)}return B;}
function parityBig(x){let r=0;while(x){x&=x-1n;r^=1}return r;}
const A=Array.from({length:1<<q},(_,g)=>D(g)),N=A.map(t=>t.map((x,i)=>x^unit(i))), S=R.map(g=>rows(N[g])), eq=[];
for(let i=0;i<q;i++)for(const p of S[i])eq.push(p<<BigInt(i*b));
for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)for(let k=0;k<b;k++)eq.push((S[j][k]<<BigInt(i*b))^(S[i][k]<<BigInt(j*b)));
const coc=q*b-echelon(eq).size;
const cob=echelon(Array.from({length:b},(_,i)=>R.reduce((s,g,j)=>s^(N[g][i]<<BigInt(j*b)),0n))).size;
for(let g=1;g<1<<q;g++){
 const K=nullBasis(N[g],b);
 for(const t of K){
   let h=0,y=0n;
   for(let i=0;i<q;i++)if(g&R[i]){
     let row=0n;for(let k=0;k<b;k++)if(parityBig(t&A[h][k]))row^=unit(k);
     y^=row<<BigInt(i*b);h^=R[i];
   }
   eq.push(y);
 }
}
return {labels,q,coc,cob,cyclic:q*b-echelon(eq).size-cob};
}
for(const [l,q] of [[[1,2],2],[[1,2,4],3],[[1,2,3],2],[[1,2,4,8],4],[[1,2,4,7],3],[[1,2,3,4],3]])console.log(count(l,q));
```
