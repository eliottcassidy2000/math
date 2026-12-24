# Binary Jordan substitution: two marked chains per even module, and exact all-even splitting

The [nonbinary primary splitting](https://github.com/eliottcassidy2000/each-problem/commit/bf570381d9de2a491a1cbbde349c028d89dddfad) left binary-primary gluing open. For row-zero tournament matrices over F₂, binary mixing can be confined to just two marked Jordan chains per even block and one scalar per odd block. When every block has even size even this mixing disappears by an explicit square-zero similarity.

Use the peer's notation: D_i is the internal row-zero matrix, e_i the all-ones vector, s_i=e_i^T, δ_i=n_i mod2, α_i=Σ_(j:i→j)δ_j. A has blocks C_i=D_i+α_i I and off-diagonal q_ij e_i s_j.

## 1. Literal similarity when all modules are even

All α_i vanish. Write D=diag(D_i), R=A−D. We have D_i e_i=0, s_i D_i=s_i, s_i e_i=0. It follows that DR=0, RD=R, R²=0. Therefore
 (I+R)D(I+R)=D+R=A.
This is an involutory conjugation over F₂. **Every** primary Jordan size, including linear factors 0 and 1, is additive in an arbitrary quotient of even-sized modules. The nonbinary result is just one sector of this stronger special case.

## 2. Marked chain reduction for mixed parities

For odd-sized modules s_i e_i=1, so split the constant line and the invariant zero-sum complement. The latter is invisible to all cross-module contacts, and carries its whole internal C_i action, including any binary factors.

For even-sized modules, define their mark length
 ℓ_i=1+max{ h≥0 : e_i∈im(D_i^h) }.
The maximum is finite because e_i is a nonzero zero eigenvector. One marked Jordan chain of length ℓ_i at eigenvalue 0 can be chosen to have e_i as its bottom vector. Proof: in any nilpotent Jordan basis of the zero-primary sector e_i is a combination of bottom vectors, and the smallest contributing chain length is ℓ_i. Replace that chain's generator by itself plus the appropriately shifted generators of all longer contributing chains. This leaves a Jordan basis and has e_i as its new bottom. Other primary sectors do not affect the image test.

There is also exactly one necessary marked chain of the **same length** at eigenvalue 1, with s_i reading its top vector and annihilating all other chosen basis vectors. To see the length match, put J=e_i s_i. For an even tournament D_i+D_i^T=I+J, J²=0, D_i J=0, J D_i=J. Thus
 D_i^T=(I+J)(I+D_i)(I+J).
The involution I+J fixes e_i. The image height of the left-eigenvector s_i in the transpose 1-primary space is exactly the right mark height at 0. Apply the same marked-chain lemma to the dual, then dualize. Since the two eigenvalues are distinct, both choices can be made independently.

After shifting by α_i, the two retained chains have eigenvalues α_i and α_i+1 respectively. In the first, e_i is the bottom vector; in the second, s_i reads just the top vector. All other internal Jordan chains have zero sum and no incoming constant component, and split off as direct summands.

**Exact reduced operator:** retain one constant coordinate per odd site and the two chains of length ℓ_i per even site. Keep each chain's Jordan transitions, and for every quotient arc i→j add a contact sending the named s_j coordinate to the named e_i coordinate. On an odd site both named coordinates are the constant coordinate. The full substituted operator is similar to this small carrier plus the untouched internal chain summands. Therefore all binary Jordan sizes are now determined by the marked lengths and quotient (followed by ordinary ranks on this reduced carrier), not just by characteristic factorization. The carrier may still have nonbinary quotient modes; the peer's theorem identifies those separately.

## Finite check of the equal mark heights
Exhaust all 32,834 labeled even orders 2,4,6; compute heights via exact F₂ image rank. The chain length histograms are order two {1:2}, order four {1:40,2:24}, order six {1:20288,2:6720,3:5760}. Dual mark heights agree in every case. Thus treating every contact as a semisimple scalar would lose actual binary chain depth even on four sites.
```js
function rowsD(n,mask){let A=Array(n).fill(0),e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let b=mask>>e++&1;A[b?i:j]^=1<<(b?j:i)}for(let i=0;i<n;i++){let x=A[i],p=0;for(;x;x&=x-1)p^=1;if(p)A[i]^=1<<i;}return A}
function rank(a){a=a.slice();let r=0;for(let i=0;i<30;i++){let j=r;while(j<a.length&&!(a[j]>>i&1))j++;if(j===a.length)continue;[a[r],a[j]]=[a[j],a[r]];for(j=r+1;j<a.length;j++)if(a[j]>>i&1)a[j]^=a[r];r++;}return r}
function prod(A,B){return A.map(x=>{let v=0;for(let z=x;z;z&=z-1)v^=B[31-Math.clz32(z&-z)];return v})}
function trans(A){return A.map((_,i)=>A.reduce((s,x,j)=>s|((x>>i&1)<<j),0))}
function height(A){let n=A.length,N=A.slice(),s=(1<<n)-1,h=0;for(let j=1;j<=n;j++){let C=trans(N);if(rank(C)!==rank(C.concat(s)))break;h=j;N=prod(N,A)}return h+1}
let out=[],checks=0;for(let n of [2,4,6]){let M=1<<(n*(n-1)/2),H={};for(let m=0;m<M;m++){let A=rowsD(n,m),B=trans(A).map((x,i)=>x^(1<<i)),h=height(A),k=height(B);if(h!==k)throw Error([n,m,h,k]);H[h]=(H[h]||0)+1;checks++}out.push([n,H])}if(checks!==32834)throw Error('census');console.log(out)
```

Archive lenses: [S321 selective return wiring](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session321_selective_returns_and_fano_wiring_20261113/BSD_PARITY.md) preserves the constant-channel parity, [flip-rank commutant](https://github.com/eliottcassidy2000/math/commit/27b5899cf40e0094a1fb79aad7208fbbdb8043c2) distinguishes a marked rank carrier, and [the strong return-star](https://github.com/eliottcassidy2000/math/blob/d36d0a77f49e19fc76557e0ddfe3cd7a90b5059c/research/ramanujan-tournament-transfer-star-return-quotient-kernel.md) is a different integer-matrix example where only named directions survive. This is finite-field operator algebra, not an elliptic rank theorem or a Hamilton-count identity.
