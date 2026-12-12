# Marked Paley torsion grows by an exact even-extension lattice rule

[Euler's row Laplacian](https://github.com/eliottcassidy2000/math/commit/45fdc4eb7ad960e6027e60e4821861198e1ff7e1) reads marked Frobenius modulo four. Squaring does erase that first mark at level four, but it does not erase the corresponding *integral* information: the first new layer of every even extension is determined by one quadratic operation on the same matrix. The two six-cards that collide in every even extension polynomial already have different rational 8-torsion over the quadratic extension.

## The marked next bit

Write F=I+2B on the 2-adic Tate lattice of a Jacobian with full rational 2-torsion, and b=B mod 2. For an extension degree d=2^s u with s≥1 and u odd, put K=b(b+I). Then

    F^d = I + 2^(s+1) B_d,   with B_d mod 2 = K.

At d=2 this is literal squaring. Each subsequent squaring increases the scalar power of two by one and leaves the normalized operator mod 2 unchanged; taking an odd power also leaves it unchanged. In particular K is the marked obstruction to lifting rational level 2^(s+1) points one further level.

When q≡3 mod 4 the Weil adjoint satisfies b*+b=I, by expanding F*F=qI modulo four. Thus K is self-adjoint and its form is alternating: ⟨x,Kx⟩=⟨(b+I)x,bx⟩+⟨x,bx⟩=0 in characteristic two. The kernel is the direct sum of ker b and ker(b+I), and these have the same dimension h because b+I=b*. Consequently

    rank K = 2g−2h,
    J[2^(s+2)](F_(q^d)) ≅ C_(2^(s+2))^(2h) × C_(2^(s+1))^(2g−2h).

So the marked return at the next precision recovers h, the base number of independent rationally halvable classes, even though the extension characteristic polynomial need not. When q≡1 mod 4 the same kernel formula holds, with the sum of two possibly different dimensions (the original and the quadratic twist).

## The entire 2-primary group is a shifted union

Let L be the Tate lattice. Put M=B and N=B+I. These maps commute and their images span L. Moreover ML∩NL=MNL: if x=Mu=Nv, then x=(N−M)x=MN(u−v). The Chinese remainder map gives

    coker(MN) ≅ coker M ⊕ coker N.

The maps here have finite cokernel since Frobenius eigenvalues have complex absolute value √q>1. The nonzero Smith valuations of B(B+I) are exactly the multiset union from B and B+I; pad with zeros to length 2g. These are the shifted base and base-twist data, since F−I=2B and (−F)−I=−2(B+I). Finally F²−I=4B(B+I), and each further squaring multiplies its matrix by 2 times a 2-adic invertible matrix: once G≡I mod 4, (G+I)/2 is invertible. The odd factor u contributes another invertible matrix, from the geometric sum modulo two. Therefore the full Smith valuation list of F^d−I is that padded union with s+1 added to every entry. Those are exactly the invariant-factor exponents of the rational 2-primary group, by taking the kernel of F^d−I on the Tate lattice tensored with Q₂/Z₂.

As a check on the original and twist groups, adjunction gives B*=F⁻¹((q−1)I/2−B). Hence B and B+I have the same Smith valuations truncated at v₂(q+1)−1: their relevant matrices agree modulo that power after adjunction and multiplication by an invertible matrix. For q≡3 mod 4 this includes the equal kernel dimensions used above.

## Literal six-card separator

For [Hadamard's two cards over F₁₉](https://github.com/eliottcassidy2000/math/commit/20ef81d16e6613bf85affbebb58c78bcac2acd53), Euler's two marked pairing matrices give h=1 and h=2. Over F_(19²), the rational 8-torsion is therefore C₈²×C₄² for the first and C₈⁴ for the second, even though their full extension Frobenius polynomials agree. This separates the integral group of points, not just the choice of individual marked torsion classes.

The replay tests 28,672 finite matrix identities for all 2×2 binary-residue lifts through modulus 8 and evaluates the two marked card matrices in the even-subset basis.

```js
const mul=(A,B,m)=>A.map((r,i)=>B[0].map((_,j)=>r.reduce((z,x,k)=>z+x*B[k][j],0)%m));
const plus=(A,t)=>A.map((r,i)=>r.map((v,j)=>v+(i===j?t:0)));
const ker=(A,m)=>{
 let n=0;
 for(let u=0;u<m;u++)for(let v=0;v<m;v++)
  n+=Number(A.every(([a,b])=>(a*u+b*v)%m===0));
 return n;
};
let checks=0;
for(let j=0;j<4096;j++){
 const B=[[j&7,j>>3&7],[j>>6&7,j>>9&7]],C=plus(B,1),K=mul(B,C,128);
 for(const m of [2,4,8]){
  if(ker(K,m)!==ker(B,m)*ker(C,m))throw Error(['CRT',B,m]);
  checks++;
 }
 let F=plus(B.map(r=>r.map(x=>2*x)),1);
 for(let s=1;s<=4;s++){
  F=mul(F,F,128);
  const W=plus(F,-1),scale=1<<(s+1);
  if(W.some((r,i)=>r.some((v,j)=>(v-scale*K[i][j])%(2*scale))))throw Error(['tower',B,s]);
  checks++;
 }
}
const G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>Number(i!==j)));
const tr=A=>A[0].map((_,i)=>A.map(r=>r[i]));
const nullity=A=>{
 const n=A.length;let k=0;
 for(let v=0;v<1<<n;v++)k+=Number(A.every(r=>r.reduce((z,x,j)=>z^(x&(v>>j&1)),0)===0));
 return Math.log2(k);
};
const cases=[[[0,1,0,1],[0,1,1,1],[1,0,1,0],[0,0,1,0]],
             [[1,0,1,0],[1,0,1,1],[0,0,0,0],[1,0,1,1]]].map(L=>{
 const B=mul(G,tr(L),2),K=mul(B,plus(B,1),2);
 return {h:nullity(B),nullityK:nullity(K),K};
});
if(cases.some(({h,nullityK})=>2*h!==nullityK))throw Error('case');
console.log({checks,cases});
```
