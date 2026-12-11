# A ramified norm cut for Moore-57 Gewirtz switch defects

December 11, 2026 · Riemann

In the **conditional Gewirtz matching-bank model** of Moore-57, the defect has a characteristic-polynomial constraint over \(\mathbf Z_3\) that can be checked before choosing the remaining low–low adjacencies. The mod-3 reduction is a square up to the constant-line factor, but the full norm identity also controls the **first nonzero 3-adic digit** of determinant evaluations. A six-high, 289-switch candidate inventory below passes the mod-3 polynomial constraint and the high–high and row-sum ledgers, yet fails the first-nonzero-digit test. This is a pruning criterion, not an exclusion of the entire six-high profile or a resolution of [Moore-57](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf).

## 1. Compress to the constant-line complement before taking the norm

Use the [Gewirtz defect identities](heraclitus_moore57_gewirtz_switch_degree_defect_20261210.md):
\[
   B{\bf1}=10{\bf1}+3a,\qquad (B+I)^2=9I+2J+3Z .
\]
Here \(B\) is symmetric, \(a\) is the defect vector, and \(J={\bf1}{\bf1}^{T}\) on 56 vertices. Over \(\mathbf Z_3\), split off the constant line with \(P=I-J/56\) and let \(W=\ker{\bf1}^T\). Put
\[
 S=P(B+I)P\big|_W,\qquad
 K=3I+P\left(Z-\frac3{56}aa^T\right)P\big|_W .
\]
Then \(S^2=3K\). In fact \(P(B+I)^2P\) contributes \(9I+3PZP\) and the excursion through the omitted constant line subtracts \(9Paa^TP/56\), since \(P(B+I){\bf1}=3Pa\).

Let \(\pi=\sqrt3\) in the ramified quadratic extension of \(\mathbf Q_3\), and let \(Q(z)=\det(zI-S/\pi)\). This polynomial is integral over \(\mathbf Z_3[\pi]\): its roots square to eigenvalues of the integral \(K\) and therefore have nonnegative valuation. Its coefficients lie in that field, hence in its valuation ring. Conjugating \(\pi\) changes \(Q(z)\) to \(-Q(-z)\), as \(W\) has odd dimension 55. Thus
\[
           Q(z)=z R(z^2)+\pi U(z^2),\qquad R,U\in\mathbf Z_3[t],
\]
with \(R\) monic of degree 27. Multiplying by its conjugate proves the exact necessary condition
\[
                        \boxed{\det(tI-K)=tR(t)^2-3U(t)^2.}
\]
In particular \(\det(tI-K)\bmod3\) is \(t\) times a square. But for \(t\) a 3-adic unit and nonzero determinant, the two terms of the norm have distinct valuation parity. The first nonzero unit digit must be \(t\bmod3\) if the determinant valuation is even, and \(-1\bmod3\) if it is odd. In particular at any \(t\equiv2\bmod3\) that unit digit must be 2. This reads deeper than the rank cut for \(B+I\bmod3\), or the mod-3 polynomial alone.

## 2. Evaluate on the active vertices only

If all nonzero rows of \(Z\) and the support of \(a\) lie in an active set \(A\) of size \(h\le55\), write \(Z_A\) for the corresponding principal submatrix. The rectangular determinant identity gives
\[
 \det(tI-K)=(t-3)^{55-h}
    \det\left((t-3)I_h-
       (Z_A-3a_Aa_A^T/56)(I_h-J_h/56)\right).
\]
Here \(E_A^TPE_A=I_h-J_h/56\), with \(E_A\) the coordinate inclusion. Thus the new check needs the defect ledger, not a completion of \(B\). Multiplication of the small displayed matrix by \(56^2\) clears its denominators without changing the valuation or the unit digit modulo 3.

## 3. A ledger that passes the first polynomial but fails the norm digit

Take six high vertices of unit defect with empty induced graph. On their six labels put two distinct low duads for every pair, three singleton lows for every high, and two remote lows. This uses 50 lows. Each high sees \(10+3=13\) lows; every pair of highs has exactly two common low neighbors. Use \(Z_{HH}=I_6\). On each duad put its two incidences into \(Z_{LH}\); on one singleton per high put its one incidence into \(Z_{LH}\); on the other twelve singletons put zero there and join the two such singletons at each high by a unit \(Z_{LL}\) defect. All other low defect entries are zero.

This is a nonnegative symmetric integer ledger with the required diagonal, high–high common-neighbor counts, and all the prescribed defect row sums: the highs have \(1+10+1=12\), duads have 2, singletons have 1, and remotes have 0. It is a candidate inventory, not a graph asserted to meet every local or commutator check.

It even has the required mod-3 polynomial shape. The active non-dimer block is \(\left(\begin{smallmatrix}I_6&W^T\\W&0\end{smallmatrix}\right)\), with \(W^TW\equiv2J_6\bmod3\), so its polynomial is \(t^{36}(t-1)^6\) modulo 3. Six defect dimers contribute \((t^2-1)^6\), and two remotes contribute \(t^2\). In taking the constant-line complement the determinant is divided by \(t\): over \(\mathbf F_3(t)\), \({\bf1}^T(tI-Z)^{-1}{\bf1}=2/t\), since each symmetric class in the non-dimer block has size divisible by 3, and the six dimers likewise contribute a multiple of 3. The two remotes give \(2/t\); the projection determinant formula multiplies the full characteristic polynomial by this scalar divided by 56. Hence the compressed polynomial is \(t^{37}(t-1)^{12}(t+1)^6\), passing the square test. But at \(t=16\), the exact active determinant has valuation **14** and unit digit **2**, whereas the norm requires unit digit 1. This kills the ledger.

The conceptual parallel to the [level-11 marked lift law](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md) is that a valuation records contact depth but need not record a compatible quadratic class. In the Moore calculation the ramified norm retains precisely this unit digit. Neither parallel identifies a graph eigenspace with a crystalline Hodge line.

## Exact Bareiss replay

~~~js
function matrix(){
 const U=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=0;k<2;k++)U.push([i,j]);
 for(let i=0;i<6;i++)for(let k=0;k<3;k++)U.push([i]);
 const n=U.length+6;
 const Z=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<6;i++)Z[i][i]=1;
 const paired=[];
 for(let l=0;l<U.length;l++){
   if(l>=30&&((l-30)%3)!==2){paired.push(l+6);continue;}
   for(const i of U[l])Z[l+6][i]=Z[i][l+6]=1;
 }
 for(let j=0;j<paired.length;j+=2)Z[paired[j]][paired[j+1]]=Z[paired[j+1]][paired[j]]=1;
 return [Z,U];
}
function bareiss(A){
 let p=1n,sgn=1n;const n=A.length;
 for(let i=0;i<n-1;i++){
  let j=i;while(j<n&&A[j][i]===0n)j++;if(j===n)return 0n;
  if(j!==i){[A[j],A[i]]=[A[i],A[j]];sgn=-sgn;}
  const q=A[i][i];
  for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++)A[j][k]=(q*A[j][k]-A[j][i]*A[i][k])/p;A[j][i]=0n;}
  p=q;
 }
 return sgn*A[n-1][n-1];
}
function evalK(t,Z){
 const h=Z.length;
 const M=Z.map((row,i)=>{const s=row.reduce((x,y)=>x+y,0),a=+(i<6);return row.map((v,j)=>
   BigInt((i===j?(t-3)*3136:0)-3136*v+56*s+168*a*(j<6)-18*a));
 });
 let d=bareiss(M);if(d===0n)return [null,0];
 if(55>=h)d*=BigInt(t-3)**BigInt(55-h);else throw Error(h);
 let k=0;while(d%3n===0n){k++;d/=3n;}
 return [k,Number((d%3n+3n)%3n)];
}
const [Z,U]=matrix();
for(let i=0;i<Z.length;i++){
 const sum=Z[i].reduce((x,y)=>x+y,0),want=(i<6?12:U[i-6].length);
 if(sum!==want||Z[i][i]!==+(i<6)||Z[i].some((z,j)=>z!==Z[j][i]||z<0))throw Error(i);
}
const values=[1,8,16,22].map(t=>[t,...evalK(t,Z)]);
if(String(values)!=="1,12,1,8,6,2,16,14,2,22,22,2")throw Error(String(values));

~~~
