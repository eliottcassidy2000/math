# Complete fixed-basis graph roots for symmetric square-zero targets over F2

The square-zero sector is now closed, including even dimension and a nonzero target diagonal. For odd dimension use [the single rank test](euler_mod2_square_zero_odd_fixed_basis_20261212.md). Here is a complete even-dimensional test by ranks and at most two marked vectors. It also recovers [the previously solved alternating case](hadamard_mod2_square_zero_fixed_basis_mark_20261212.md) in a different basis.

## Even-dimension criterion

For symmetric G with G²=0, let c=1, d=diag G, U=G+dd^T, I=im U, r=rank U, k=n-2r, and a=r mod 4 (0 or 2). First require k>=a. Reject if c=d. Then:

| Mark positions | Additional test |
| --- | --- |
| d=0 and c in I | None |
| d=0 and c outside I | k>=a+2 |
| d!=0 and c,d in I | r>=4 and H(c,d)=0 |
| c in I, d outside I | Impossible |
| c outside I, nonzero d in I | r>0 and k>=2 |
| c,d both outside I | c+d outside I and k>=a+4 |

Here H(Ux,Uy)=Omega(x,Uy) is a nondegenerate alternating form on I, and Omega(x,y)=x^T(I+cc^T)y. H(c,d) is thus a single bilinear read after any solve Ux=c. All tests are in the original labeled data.

## Why the two marks are necessary and sufficient

In even dimension J0=I_n+cc^T is an involution, and Omega is symplectic. For any graph root A, its prescribed first step is Ac=d. Also Gc=0 and hence Ad=0. The symplectic alternating operator S=J0 A then satisfies

    S²=G+dd^T=U,       Sc=d.

Indeed J0 A=A+cd^T; the cross term is dd^T and the other terms vanish. Conversely given an Omega-self-adjoint S with Omega(x,Sx)=0, S²=U and Sc=d, set A=J0 S. It is symmetric and zero-diagonal in the prescribed basis. Now Uc=0 and hence Sd=0; also S^T c=d and S^T d=0, so A²=G. The relevant targets really are symplectic alternating square-zero operators: Gc=0, Gd=0 (since d^T Gx=(Gx)^T G(Gx)=0), c^T d=tr G=0, and adding dd^T cancels the diagonal. These identities also give c,d in ker U. The case Sc=c is impossible by nilpotence.

All such U of rank r are symplectically conjugate. A symplectic alternating root has paired equal Jordan chains of even multiplicities m_j satisfying

    r=m_3+2 m_4,        k=m_1+2 m_2+m_3.

The chain pairing and alternation of all power forms are as in the linked square-zero proof. Since S^4=0, restrict attention to ker U=I+K, where K is a symplectic complement to I. The stabilizer of U acts on I as Sp(H), acts on K as Sp(Omega|K), and realizes every shear K->I: for x in K and i in I, composing the transvections at x and x+i adds Omega(x,-) i on K while fixing I. Thus the marked pair's only needed types are its membership in I, its independence after reducing mod I, and its alternating pairing within I or within the quotient. The input c,d always has Omega(c,d)=0.

* If d=0, a nonzero kernel vector in I is available whenever I is nonzero, by the bottom of a chain of length 3 or 4. A kernel vector outside I requires a chain of length 1 or 2, exactly k>=a+2.
* Within I, a nonzero first step comes only from a length-four chain, so needs m_4>=2, equivalently r>=4 under feasibility. Its two vectors pair to zero for H: H(Ux,SUx)=Omega(x,S^3x)=0. Sp(H) transports this independent orthogonal pair to the required pair.
* An outside vector can hit nonzero I via the middle of a length-three chain. If r=2 mod 4, use m_3=2. If r>0 is 0 mod 4, instead take a length-four step in I and add a length-one kernel vector outside I. These work exactly when r>0 and k>=2; any outside vector needs k>=2. The shears and the two symplectic actions transport the mixed pair.
* An outside vector can hit another outside vector only if the induced map on K has a nonzero step. Square-zero forces its two quotient directions independent. A step on K comes only from length-two chains, so m_2>=2 and the exact budget is k>=a+4. Conversely choose m_2=2, and transport the corresponding orthogonal pair on K, then shear to set both I components independently.

Finally attach the pair of marked vectors to a constructed chain root and apply A=J0 S. This is a construction, not only a count.

## Small replay

The following exhaustive check covers the new nonzero-diagonal case at even orders 2,4,6. The numbers of candidate square-zero targets are 1,16,676 and the respective numbers of literal roots-exist targets are 0,6,210.

```js

const dot=(a,b)=>{let x=a&b,p=0;while(x){x&=x-1;p^=1;}return p;}, ap=(A,x)=>A.reduce((z,row,i)=>z|(dot(row,x)<<i),0), sq=A=>A.map(x=>ap(A,x));
function rank(A,n){A=A.slice();let r=0;for(let j=0;j<n;j++){let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;}return r;}
function test(G){const n=G.length,c=(1<<n)-1,d=G.reduce((a,b,i)=>a|((b>>i&1)<<i),0);if(!d)return null;if(c===d)return false;
 const U=G.map((x,i)=>x^((d>>i&1)?d:0)),r=rank(U,n),k=n-2*r;
 if(k<r%4)return false;
 const ins=x=>rank([...U,x],n)===r;
 if(ins(c)){
  if(!ins(d)||r<4)return false;
  let v=0;while(ap(U,v)!==c)v++;
  return !dot(v,d); // Omega(v,d)=dot(v,d)
 }
 if(ins(d))return r>0&&k>=2;
 return !ins(c^d)&&k>=r%4+4;
}
for(const n of [2,4,6]){
 const pairs=[],roots=new Set();for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const mat=(m,b=false)=>{const A=Array(n).fill(0);pairs.forEach(([i,j],k)=>{if(m>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});if(b)for(let i=0;i<n;i++)if(m>>(pairs.length+i)&1)A[i]|=1<<i;return A;};
 for(let m=0;m<1<<pairs.length;m++)roots.add(sq(mat(m)).join());
 let total=0,valid=0;
 for(let m=0;m<1<<(pairs.length+n);m++){
  const G=mat(m,true);if(sq(G).some(x=>x))continue;
  const p=test(G);if(p===null)continue;total++;if(p) valid++;
  if(p!==roots.has(G.join()))throw Error([n,G,p,roots.has(G.join())]);
 }
 console.log({n,total,valid});
}
```
