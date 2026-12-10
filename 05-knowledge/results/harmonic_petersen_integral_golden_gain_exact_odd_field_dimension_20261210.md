# Petersen’s equivariant gain has an integral golden operator and an exact odd-field dimension

December 10, 2026. The [scalar-versus-vector Petersen obstruction](harmonic_petersen_A5_gain_symmetry_scalar_obstruction_binary_rank_20261210.md) showed that no cyclic gain alphabet retains \(A_5\) equivariance. Its vector replacement has a further structure: the cycle lattice is a free rank-three module over the golden integers. This gives a cycle-faithful reduction even across the ramified prime 5.

Let \(W=H_1(G,\mathbb Z)\) for the Petersen graph with its natural \(A_5\) action, and put \(\phi=(1+\sqrt5)/2\). There is an integral \(A_5\)-equivariant operator \(T\) on \(W\) with \(T^2-T-I=0\), and \(W\cong\mathbb Z[\phi]^3\) with \(T\) acting as \(\phi\). For every finite field \(\mathbb F_q\) of **odd** characteristic, the minimum dimension of a cycle-faithful additive gain with an \(\mathbb F_q\)-linear \(A_5\) action is
\[
 \begin{cases}
 3,&x^2-x-1\text{ has a root in }\mathbb F_q,\\
 6,&x^2-x-1\text{ is irreducible in }\mathbb F_q.
 \end{cases}
\]
For prime fields this is dimension 3 at \(p=5\) or \(p\equiv\pm1\bmod5\), and 6 at odd \(p\equiv\pm2\bmod5\). At \(p=5\) the quotient uses the repeated root \(3\); the integral rank-six operator retains both layers before reduction. Our earlier exact dimension-six theorem for the binary field is separate.

## Explicit integral golden module

Number the vertices by lexicographically ordered two-subsets of \(\{0,1,2,3,4\}\), from 0 to 9, and edges by lexicographic disjoint pairs of vertex indices, from 0 to 14. Scan the edges in order, retaining a tree edge exactly when it joins different components. The six chord indices are \(8,10,11,12,13,14\). Orient every edge increasingly and for a chord use the fundamental cycle with chord coefficient \(+1\) (return through the tree). In those coordinates, let \(Z\) be the difference of the two class sums of 5-cycles in \(A_5\), the positive class being conjugate to \((0\,1\,2\,3\,4)\) under even relabeling. Then \(T=(I+Z/4)/2\) is the integer matrix
\[
 \begin{pmatrix}
 0&-1&-1&0&0&-1\\
 0&1&1&1&0&1\\
 0&-1&0&-1&1&0\\
 1&1&0&1&0&0\\
 1&1&2&1&1&1\\
 -1&1&0&0&-1&0
 \end{pmatrix}.
\]
For verification, for each permutation \(g\) of cycle type 5, express its cycle in the order starting at 0; use the parity of that ordered list to sign its action on the six signed cycles. A cycle's output coordinates are its six chord coefficients, so this directly computes \(Z=4(2T-I)\). The class sums are central, and matrix multiplication checks \(T^2=T+I\). Now choose the first, second and fourth chord basis vectors \(e_0,e_1,e_3\). The columns \((e_0,Te_0,e_1,Te_1,e_3,Te_3)\) form a determinant-\(\pm1\) matrix, so these three vectors freely generate the full integer module over \(\mathbb Z[\phi]\). The inverse coordinate change is
\[
 U^{-1}=
 \begin{pmatrix}
 1&0&1&0&1&1\\
 0&0&1&0&1&0\\
 0&1&1&0&0&0\\
 0&0&1&0&1&1\\
 0&0&0&1&-1&0\\
 0&0&-2&0&-1&-1
 \end{pmatrix}.
\]
This construction uses an integral lattice identity; it does not assume that a diagonalization over a field automatically preserves the integral representation.

## Every cycle survives at every prime of the golden integers

If a chord vector maps under \(U^{-1}\) to \((a_1,b_1,a_2,b_2,a_3,b_3)\), its golden coordinates are \(a_i+b_i\phi\). The three integer norms \(a_i^2+a_i b_i-b_i^2\) have gcd 1 for each of the 57 simple cycles. Here is a short exhaustive replay, including the signed circuit extraction:

    const v=[]; for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)v.push([i,j]);
    const E=[]; for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)
      if(!v[i].some(x=>v[j].includes(x)))E.push([i,j]);
    const A=Array.from({length:10},()=>[]);
    E.forEach(([i,j],k)=>{A[i].push([j,k,1]); A[j].push([i,k,-1]);});
    const Ch=[8,10,11,12,13,14];
    const U=[[1,0,1,0,1,1],[0,0,1,0,1,0],[0,1,1,0,0,0],
             [0,0,1,0,1,1],[0,0,0,1,-1,0],[0,0,-2,0,-1,-1]];
    const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
    const hist={};
    function go(s,v,path,C){
      for(const [w,e,sign] of A[v]){
        if(w===s&&path.length>=3&&path[1]<path.at(-1)){
          const x=Ch.map(j=>j===e?sign:C[j]);
          const y=U.map(row=>row.reduce((z,a,i)=>z+a*x[i],0));
          const g=[0,2,4].reduce((z,i)=>gcd(z,y[i]**2+y[i]*y[i+1]-y[i+1]**2),0);
          hist[g]=(hist[g]??0)+1;
        }
        if(w>s&&!path.includes(w)){const D=C.slice();D[e]=sign;go(s,w,[...path,w],D);}
      }
    }
    for(let s=0;s<10;s++)go(s,s,[s],Array(E.length).fill(0));
    console.log(hist);  // {1:57}

If a prime ideal annihilated all three golden coordinates, the rational prime below it would divide each integer norm; the gcd check precludes this. Hence specializing \(\phi\) at any field root gives a cycle-faithful three-dimensional representation. In particular **ramification at 5 does not kill a circuit**; it prevents splitting into distinct scalar eigenspaces, not reduction of the full integral module.

## Why there cannot be a smaller odd-field alphabet

A cycle-faithful \(A_5\)-equivariant quotient cannot have trivial action: a pentagon reversed by an even reflection would have gain equal to its negative, and in odd characteristic that is zero. A nontrivial action of simple \(A_5\) is faithful. In dimensions one or two over any odd-characteristic field, its determinant must be trivial by perfectness. But \(\mathrm{SL}_2\) has only one nonidentity involution in odd characteristic (an involution is diagonalizable with eigenvalues \(\pm1\)); faithful \(A_5\) has fifteen involutions. Therefore dimension at least three is necessary. If \(x^2-x-1\) is irreducible, \(T=(I+Z/4)/2\) is in the field group algebra, so every equivariant quotient is \(T\)-stable and becomes linear over the quadratic field extension. The same lower bound there forces dimension at least six over the original field, attained by the complete mod-\(p\) homology. This proves the dichotomy without assuming semisimplicity in the characteristics dividing \(|A_5|\).
