# Irreducible stars and a rooted-tree construction by residues

The [cubic endpoint construction](hadamard_symmetric_cubic_contacts_and_path_realization_20261212.md) extends in a direction different from [Euclid's nonuniform quintic paths](https://github.com/eliottcassidy2000/math/commit/b3a56ed34a38e9a52aa4b61958b6406d6ed2d025). For every monic irreducible polynomial P of degree d>=2 over an even field F_Q, a weighted symmetric star on d specified labels with a specified center realizes P **if and only if Q>=d−1**. Its number of realizations is the falling factorial Q(Q−1)...(Q−d+2), independent of P. The star and the path both spend d−1 contacts. The star needs distinct leaf marks, whereas the path uses ordered division. At Q=4 and d=5 there are exactly 24 stars on a fixed support for every P, even when the weighted-path count changes with P.

## Direct target placement

Write x_i for the d−1 leaf diagonals and L=product(X+x_i), the center diagonal c and squared contacts A_i. The determinant is
```
P = (X+c)L + sum_i A_i L/(X+x_i).
```
If two leaves share a diagonal, the corresponding linear factor divides every term. Irreducibility forces distinct marks. Conversely choose any ordered distinct leaf marks. The trace coefficient fixes c; evaluation fixes A_i=P(x_i)/product_(j≠i)(x_i+x_j), all nonzero. Take the unique square roots in F_Q. The proposed determinant has the same leading two coefficients and the same d−1 evaluations as P; it is P. The same repeated-leaf obstruction applies at any vertex of any tree if two leaf neighbors share a mark.

## Complete inverse gluing on any rooted tree, with one marked deletion polynomial

Let P be the desired characteristic polynomial at a root and Q0 the characteristic polynomial after deleting the root, with deg Q0=deg P−1 and gcd(P,Q0)=1. Keep both, not just P. The following is an exact recursive grammar for symmetric weighted realizations on any fixed rooted tree, with all its contacts nonzero.

1. Assign the full primary powers of Q0 among the children, in their prescribed sizes, to give monic pairwise coprime polynomials P_i with product Q0. If P_i and P_j shared a factor, that factor would divide Q0 and every term of the determinant rooted at this vertex, hence divide P.
2. In the ring modulo P_i, compute the canonical residue C_i = P/(Q0/P_i) mod P_i. Demand degree exactly deg(P_i)−1. Its nonzero leading coefficient A_i fixes the squared contact; C_i/A_i is the desired monic deletion polynomial for that child. Since gcd(P,Q0)=1 and the other factors are invertible, the child's two polynomials are coprime as well.
3. Recurse on each child with (P_i,C_i/A_i). The root's diagonal is forced by the trace. A singleton requires its deletion polynomial to be 1 and is then automatic.

Necessity follows from the rooted matching expansion
```
P=(X+c)Q0 + sum_i A_i Q_i (Q0/P_i),
```
where Q_i is the deletion polynomial at the child root. Conversely the reconstructed polynomial has the same leading two coefficients and the same residue mod each P_i. Subtracting from P gives a multiple of Q0 of degree <deg Q0; it is zero. Thus every accepted allocation produces one and only one weighted matrix, including its square-root contacts; every realization appears. The full recursive gluing is a product of local residue allocations, not a scan over K-valued edge maps. When the top P is irreducible the initial coprimality is automatic, regardless of the chosen monic Q0 of the required degree.

On a path rooted at an end there is just one child; the operation is monic Euclidean division with a degree-drop check. On a star the operation is precisely the distinct linear slots above. On a path rooted in the middle, or on a more branched tree, whole primary powers are the indivisible routing units. This is a concrete path/branch distinction for tournament comparison geometry: the same spectral carrier assembles by division in one view and by CRT in another, and the marked deletion polynomial is what makes their composition exact. Neither is a Hamiltonian-path count or an absolute-shtuka construction.

## Replay

All weighted stars through degree five over F_2 and F_4 and through degree three over F_8, including zero contacts. For every irreducible target the literal count matches the falling factorial (a zero contact cannot realize an irreducible target). 
```js
for(const q of [2,4,8]){
 const ip={2:3,4:7,8:11}[q],w=Math.log2(q),mask=q-1;
 const mul0=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=ip;}return z;};
 const F=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>mul0(a,b)));
 const sm=(A,u)=>{let z=0;for(let i=0;A;A>>>=w,i+=w)z|=F[A&mask][u]<<i;return z;};
 const deg=A=>Math.floor((31-Math.clz32(A))/w);
 function rem(A,B){while(A&&deg(A)>=deg(B))A^=sm(B,(A>>>(w*deg(A)))&mask)<<(w*(deg(A)-deg(B)));return A;}
 function star(diag,edges){
  const k=edges.length,R=diag.slice(1);let P=1;
  const lin=(A,t)=>(A<<w)^sm(A,t);
  for(const t of diag)P=lin(P,t);
  for(let j=0;j<k;j++){let M=1;for(let i=0;i<k;i++)if(i!==j)M=lin(M,R[i]);P^=sm(M,F[edges[j]][edges[j]]);}
  return P;
 }
 for(let n=2;n<=(q===8?3:5);n++){
   const N=q**n,T=q**(2*n-1),counts=new Uint32Array(N);
   for(let m=0;m<T;m++){
    const v=Array.from({length:2*n-1},(_,i)=>m>>>(w*i)&mask);
    counts[star(v.slice(0,n),v.slice(n))^N]++;
   }
   let k=0, expected=1;
   for(let j=0;j<n-1;j++)expected*=Math.max(0,q-j);
   for(let A=N;A<2*N;A++){
    let irred=true;
    for(let d=1;d<=Math.floor(n/2)&&irred;d++)for(let B=q**d;B<2*q**d;B++)if(!rem(A,B)){irred=false;break;}
    if(irred){k++;if(counts[A^N]!==expected)throw Error([q,n,A,expected,counts[A^N]]);}
   }
   console.log({q,n,checked:T,irreducibles:k,count:expected});
 }
}
```
