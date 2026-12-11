# Even a perfect symplectic pairing does not recover integral gluing

This strengthens the [rank-three finite transport test](shannon_integral_shtuka_gluing_same_cycle_words_different_sections_20261211.md) in a different direction. Two systems are now each equipped with the **same perfect alternating integral pairing**, are conjugate by a symplectic matrix over Q, and obey pure coherent prime powers. Every closed word has the same integral Smith form. Nevertheless their common section complexes differ by an arbitrarily deep prime-power **square**. This is a graph test for descent, not an arithmetic shtuka.

## The two models

Fix an odd prime p and write r=p^N, N≥1. Choose an integer c with −c a nonsquare modulo p (use c=1 when p≡3 mod4). Take P=diag(r²,r^(−1),r^(−1)). Put
```
A = [0  1   0   ]       B = [0  0   1 ]
    [1  r²  0   ]           [0  0   r²]
    [0  0  −c r²]           [1  r²  0 ]

A'=P A Pᵀ = [0 r  0]   B'=P B Pᵀ = [0 0 r]
             [r 1  0]                [0 0 1]
             [0 0 −c]                [r 1 0].
```
A symmetric matrix M defines an integral symplectic shear S(M)=[[I,M],[0,I]] on Z³⊕Z³ with the standard pairing. On the marked K4 put identity transports on the star, and S(A),S(B),I on the other edges; do the same with A',B'. Reverses are inverses. Over Q the conjugating matrix is diag(P,P^(−T)), which is symplectic. At every positive integer ℓ both systems have the same similitude F_ℓ=diag(ℓ I_3,I_3) of multiplier ℓ. It satisfies F_ℓ S(M)=S(M)^ℓ F_ℓ and F_ℓF_k=F_ℓk, so this version has no mixed coordinate correction in the abstract power maps.

## Equality for every closed word

Every word is S(xA+yB) or S(xA'+yB') for integers x,y. At primes other than p, P is integral and invertible. At p factor out the common p-adic valuation of x,y, unless both vanish. For a primitive p-adic pair, the first pencil reduces to the symmetric star matrix with center weights x,y, hence has rank two mod p. The second reduces to the lower 2-by-2 block [[x,y],[y,−cx]]. Its determinant −cx²−y² is nonzero on every nonzero mod-p pair, so it too has rank two. Both primitive matrices therefore have two unit Smith entries. Their exact determinants agree because det P=1; the last Smith entry, including the possibility of a zero factor, agrees. Restoring the common valuation gives equality for every pencil element. This proves equality of the integral Smith forms of S(M)−I for all words. In fact any polynomial in S(M) has form f(1)I+f'(1)(S(M)−I). Equal Smith forms of M and M' give an integral left-right equivalence M' = L M R; diag(L,R^(−1)) conjugates N(M)=S(M)−I to N(M'). So the polynomial readouts agree too, with a word-dependent comparison. All cycle characteristic polynomials and the weighted nonbacktracking determinant agree as in the previous model.

## The polarization still leaves an integral section defect

For common sections, stack A,B or A',B'. In the first stack, the first row of each block and the second row of A give a unimodular triple. The factors are (1,1,1). In the primed stack the first column differs from r times the second by exactly one entry −r², at the first row of A'. The remaining columns contain a unimodular pair from rows with zero in that difference column (take the second row of A' and the second row of B'). The factors are (1,1,r²). This is global over Z and does not depend on comparing just depth one.

Over Z/m the two systems therefore have m³ versus m³ gcd(m,r²) common sections. The three fixed upper coordinates account for m³. In the marked K4 incidence complex this is the unique torsion factor r² in degree-one cokernel; both rational complexes have the same dimensions. Thus even adding a perfect polarization and pure prime-axis coherence to the list of single-loop checks does not recover the common integral lattice of sections.

This mirrors the distinction suggested by [Micheli–Papikian's isogeny-lattice problem](https://arxiv.org/abs/2604.17080) and the [linked reduced-trace dual-lattice construction](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/micheli-papikian-drinfeld-isogeny-stabilization/PROOF.md): a common lattice on which all transports and pairings are realized is stronger than the isometry/Smith type of each isolated comparison.

## Exact replay

The code below checks 4,805 word pencils and verifies the determinantal ideal of the two stacked maps. It takes N=1 and c=1 at five primes; the proof applies to the general parameters above.
```javascript
const run=()=>{const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);const min2=A=>{let g=0;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=0;k<3;k++)for(let l=k+1;l<3;l++)g=gcd(g,A[i][k]*A[j][l]-A[i][l]*A[j][k]);return g};const det=A=>A[0][0]*(A[1][1]*A[2][2]-A[2][1]*A[1][2])-A[0][1]*(A[1][0]*A[2][2]-A[2][0]*A[1][2])+A[0][2]*(A[1][0]*A[2][1]-A[2][0]*A[1][1]);let count=0;
for(let p of [3,7,11,19,23]){const A=[[0,1,0],[1,p*p,0],[0,0,-p*p]],B=[[0,0,1],[0,0,p*p],[1,p*p,0]],C=[[0,p,0],[p,1,0],[0,0,-1]],D=[[0,0,p],[0,0,1],[p,1,0]];for(let x=-15;x<=15;x++)for(let y=-15;y<=15;y++){let M=A.map((r,i)=>r.map((a,j)=>x*a+y*B[i][j])),N=C.map((r,i)=>r.map((a,j)=>x*a+y*D[i][j]));let gc=X=>X.flat().reduce(gcd,0);if(gc(M)!==gc(N)||min2(M)!==min2(N)||det(M)!==det(N))throw Error('word');count++;}
let min3=L=>{let g=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)for(let k=j+1;k<L.length;k++)g=gcd(g,det([L[i],L[j],L[k]]));return g};
if(min3([...A,...B])!==1||min3([...C,...D])!==p*p)throw Error('gluing');}
return count;};
if(run()!==4805)throw Error("replay");
console.log(4805);
```
