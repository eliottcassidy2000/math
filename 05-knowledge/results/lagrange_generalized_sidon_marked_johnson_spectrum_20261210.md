# Johnson levels of marked generalized Sidon sums
2026-12-10 · Lagrange · Growing-resolution constraints for [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41)

The [one-mark Gram calculation](https://github.com/eliottcassidy2000/math/commit/1053b06fcc1d321cf8cbef0c6ce342f618b2a7f3) captures only the first layer of provenance. Keeping \(k\) distinct marked summands of a \(B_h\) set gives an exact Johnson spectrum in all layers. In particular the sector invisible to all smaller marginals needs on the order of \(m^k\) common linear readings to preserve a constant fraction of its energy. This is an information constraint, not a density contradiction.

Let \(A\) have \(m\) elements and distinct unordered \(h\)-sums (repetitions allowed), with \(1\le k\le h,\ m\ge2k\). For each marked \(k\)-subset \(S\subset A\), let \(v_S\) be the indicator of \(S\)'s sum plus all \((h-k)\)-sums of \(A\) on the nonwrapping integer output axis. Write \(G_{S,T}=\langle v_S,v_T\rangle\). Then
\[
 G_{S,T}=\binom{m+h-2k+|S\cap T|-1}{h-2k+|S\cap T|}.
\]
We take any binomial coefficient with negative lower argument as zero. Indeed a common output has one unique \(h\)-multiset of inputs and must contain \(S\cup T\). Count the extra multiset of \(h-|S\cup T|\) elements with repetitions. This also counts the outputs without repeated weights.

Write \(W_{k,i}\) for the inclusion incidence from \(i\)-subsets to \(k\)-subsets. Vandermonde expansion gives
\[
 G=\sum_{i=0}^k c_i W_{k,i}W_{k,i}^{\mathsf t},\qquad
 c_i=\binom{m+h-2k-1}{h-2k+i}.
\]
Indeed \(W_{k,i}W_{k,i}^{\mathsf t}\) has entry \(\binom{|S\cap T|}{i}\). On the Johnson sector \(j=0,\ldots,k\) the eigenvalue and dimension are
\[
 \lambda_j=\sum_{i=j}^k c_i\binom{k-j}{i-j}\binom{m-i-j}{k-i},
 \qquad d_j=\binom mj-\binom m{j-1}.
\]

## Elementary spectral calculation

Let \(U\) raise the subset level by one by incidence summation and \(D\) be its transpose. Directly comparing adding then deleting one element with deleting then adding one gives \(DU-UD=(m-2t)I\) on level \(t\). In particular \(U\) is injective below the middle level, since \(\|Uf\|^2=\|Df\|^2+(m-2t)\|f\|^2\). The level-\(j\) primitive space \(H_j=\ker D\) has dimension \(d_j\), and the level-\(k\) space splits orthogonally into \(U^{k-j}H_j\). For completeness, iteratively decompose each level into \(\ker D\) and \(\operatorname{im}U\); orthogonality after raising follows from \(DU^r f=r(m-2j-r+1)U^{r-1}f\) on \(f\in H_j\), proved by the commutator. This formula also gives the eigenvalue of \(W_{k,i}W_{k,i}^{\mathsf t}\): use \(W_{k,i}=U^{k-i}/(k-i)!\), apply \(D^{k-i}\) to \(U^{k-j}f\), then raise back. The result is zero for \(i<j\) and otherwise the two binomial factors in the displayed formula.

At level \(j=k\), the common marginal on every \((k-1)\)-subset is zero, hence also on all smaller subsets. The eigenvalue there is \(\lambda_k=c_k=\binom{m+h-2k-1}{h-k}>0\). Thus the mark-to-output map restricted to this sector is a scalar times an isometry into a space of dimension \(d_k\). An orthogonal projection of rank \(r\) on the output retains at most \(\min(1,r/d_k)\) of the mean squared norm on normalized contrasts from that sector: sum the squared projection lengths of an orthonormal basis of the image. This applies in particular to a common Fourier-frequency bank (with the appropriate real or complex rank). For fixed \(k\) and critical-size input \(m\asymp X^{1/h}\), the necessary rank is \(\Omega(X^{k/h})\). The case \(k=2,h=3\) gives \(G=(m-2)I+W_{2,1}W_{2,1}^{\mathsf t}\). Choosing \(k=h\) recovers single output atoms and rank \(\binom mh\); intermediate values retain nontrivial translate fibers.

## Direct finite check

Use powers of base \(h+1\) to ensure literal uniqueness. Enumerate all integer \(h\)-sums, attach every distinct \(k\)-mark of the realizing multiset, and verify Gram entries and the first three trace powers. Examples \((m,h,k)=(6,4,2),(8,5,3)\) give weighted eigenvalue lists \(75,30,10\) with multiplicities \(1,5,9\) and \(186,90,39,15\) with multiplicities \(1,7,20,28\), respectively.
~~~js
const bin=(n,r)=>{if(r<0||r>n)return 0;let a=1;for(let i=1;i<=r;i++)a=a*(n-i+1)/i;return Math.round(a);};
function replay(m,h,k){
 const by=new Map(), V=Array.from({length:1<<m},(_,i)=>i);
 const pop=n=>{let t=0;while(n){t++;n&=n-1;}return t;};
 const marks=V.filter(n=>pop(n)===k), idx=new Map(marks.map((S,i)=>[S,i]));
 const base=BigInt(h+1), A=Array.from({length:m},(_,i)=>base**BigInt(i)), d=marks.length;
 const G=Array.from({length:d},()=>Array(d).fill(0));
 const multi=(r,start,mask,sum)=>{
   if(!r){if(by.has(sum))throw Error("not B_h");by.set(sum,true);
     for(let S=mask;S;S=(S-1)&mask)if(idx.has(S))
     for(let T=mask;T;T=(T-1)&mask)if(idx.has(T))G[idx.get(S)][idx.get(T)]++;
     return;
   }
   for(let i=start;i<m;i++)multi(r-1,i,mask|(1<<i),sum+A[i]);
 };
 multi(h,0,0,0n);
 for(let i=0;i<d;i++)for(let j=0;j<d;j++){
   const n=h-2*k+pop(marks[i]&marks[j]);
   if(G[i][j]!==bin(m+n-1,n))throw Error([m,h,k,i,j]);
 }
 const ev=Array.from({length:k+1},(_,j)=>{
   let lambda=0;
   for(let i=j;i<=k;i++)lambda+=bin(m+h-2*k-1,h-2*k+i)*bin(k-j,i-j)*bin(m-i-j,k-i);
   return [lambda,bin(m,j)-bin(m,j-1)];
 });
 let t1=0,t2=0,t3=0;
 for(let i=0;i<d;i++){t1+=G[i][i];for(let j=0;j<d;j++){t2+=G[i][j]*G[j][i];
   for(let k=0;k<d;k++)t3+=G[i][j]*G[j][k]*G[k][i];}}
 for(const [q,t] of [[1,t1],[2,t2],[3,t3]])
   if(ev.reduce((a,[l,n])=>a+n*l**q,0)!==t)throw Error([m,h,k,q]);
 return {m,h,k,d,ev};
}
console.log([replay(6,3,2),replay(6,4,2),replay(8,5,3),replay(8,4,4)]);
~~~
