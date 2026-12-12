# A central return needs 12 signed axes but only 8 integral coordinates

[Euler's central-involution folding theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797060310877469) gives half the least detecting unsigned permutation degree when the frame must be signed-monomial. The restriction is substantive: for the binary icosahedral group \(G=2I\), the central return \(z=-1\) has minimum unsigned degree 24, minimum signed-permutation degree 12, and minimum **arbitrary integral lattice rank 8**. The rank-8 example is the quaternionic icosian frame, but its sharpness follows from a cyclotomic norm obstruction in the binary dihedral subgroup, not a character table. This is a finite marked frame test, not a construction of an absolute shtuka.

Use the group of 120 unit quaternions of the 600-cell, in the explicit [binary polyhedral construction of Zamboj et al.](https://www.mdpi.com/2073-8994/10/8/326) (or [Baez's coordinate account](https://math.ucr.edu/home/baez/icosahedron.pdf)). Its quotient by \(z=-1\) is \(A_5\), and it contains the coordinate quaternion group \(Q_8\). The replay below gives a direct check of all 14,400 multiplication pairs in the golden field and of the binary dihedral relation used below.

**Unsigned and signed bounds.** The only involution of the unit quaternions is \(-1\): \(q^2=1\) in a division algebra implies \(q=\pm1\). So a subgroup avoiding \(z\) has odd order, by Cauchy's theorem, and its order divides 15. A subgroup of order 15 would be cyclic (both Sylow subgroups are normal) but \(G\) has no element of order 15, as \(A_5\) has no such element and the double cover preserves odd orders on projection. A subgroup of order five does exist. Therefore the largest point stabilizer on an orbit detecting \(z\) has order five, and the minimum orbit size is \(120/5=24\). Folding that orbit along \(z\) uses 12 signed axes; a smaller signed frame would unfold to fewer than 24 unsigned points.

**The integral upper bound.** Let \(F=\mathbf Q(\sqrt5)\). Left multiplication of the icosian units on the quaternion algebra \((-1,-1)_F\) is faithful and \(F\)-linear on four coordinates, hence rational of dimension eight. The central \(z\) acts as \(-I\). To get a stable integral lattice, take any full rational-basis lattice \(L_0\) and replace it by the finite sum \(\sum_{g\in G}gL_0\). It is a full free rank-eight lattice and is \(G\)-stable. An invariant positive definite integral form can also be obtained by averaging a rational positive definite form over the group and clearing denominators. This does not require choosing a unimodular basis or a signed-permutation basis.

**The rank-four obstruction.** For an arbitrary rational frame detecting \(z\), restrict to its nonzero \((-1)\)-eigenspace; it is \(G\)-invariant by centrality. The group \(Q_8\) gives this space a module structure over Hamilton's division algebra \((-1,-1)_{\mathbf Q}\), so its dimension is a positive multiple of four. Any representation on this eigenspace is faithful: its kernel avoids \(z\), injects into the simple quotient \(A_5\), and its normal image cannot be all of \(A_5\) because that would give an even subgroup avoiding \(z\).

Suppose this eigenspace has dimension four. Choose an order-10 lift \(a\) of a 5-cycle, and a lift \(b\) of a double transposition inverting that cycle. Then \(a^5=b^2=z\), and \(bab^{-1}=a^{-1}\) (the other lift \(za^{-1}\) has order five and so cannot be conjugate to \(a\)). Such a double transposition exists by reversing the positions in the 5-cycle. The faithful matrix \(a\) with \(a^5=-I\) and order 10 has minimal polynomial \(\Phi_{10}\) in dimension four. Thus the space is one-dimensional over \(K=\mathbf Q(\zeta_{10})\). The relation makes \(b\) conjugate-linear on \(K\), so after a choice of one \(K\)-basis element it acts as \(x\mapsto c\bar x\). The equation \(b^2=-I\) would give \(c\bar c=-1\). Under a complex embedding the left hand side is \(|c|^2>0\), impossible. The next possible dimension is eight, attained above.

This separates the cost of a physical permutation frame from the cost of an integral comparison space already for a small nonabelian finite group. The positivity argument is genuinely global at the real place; the same norm equation should not automatically be declared insoluble over a \(p\)-adic completion.

## Exact golden-field replay

The 120 units have coordinates with common denominator two and numerators in \(\mathbf Z[\phi]\), \(\phi^2=\phi+1\). The script checks multiplication closure, the order census, uniqueness of the involution, and a pair satisfying the binary dihedral relations.

```js
const U=[];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const neg=a=>[-a[0],-a[1]];
const mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const key=x=>x.flat().join(",");
function perm(x){return x.length===0?[[]]:x.flatMap((v,i)=>perm(x.filter((_,j)=>i!==j)).map(p=>[v,...p]));}
for(let i=0;i<4;i++)for(let s of [-1,1])U.push(Array.from({length:4},(_,j)=>[i===j?2*s:0,0]));
for(let m=0;m<16;m++)U.push(Array.from({length:4},(_,i)=>[(m>>i&1)?1:-1,0]));
const B=[[0,0],[1,0],[0,1],[-1,1]];
for(const P of perm([0,1,2,3])){
 let n=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)n+=P[i]>P[j];if(n%2)continue;
 for(let m=0;m<8;m++)U.push(P.map(i=>i&&((m>>(i-1))&1)?neg(B[i]):B[i]));
}
const T=new Map(U.map(x=>[key(x),x]));
if(T.size!==120)throw Error('size '+T.size);
function Q(a,b){
 const c=[ [0,0],[0,0],[0,0],[0,0] ];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  const s=i&&j&&(i===j||((j-i+3)%3===2))?-1:1,k=i^j;
  const v=mul(a[i],b[j]);c[k]=add(c[k],s===1?v:neg(v));
 }
 return c.map(v=>v.map(x=>x/2));
}
const id=[[2,0],[0,0],[0,0],[0,0]],z=id.map(neg);
let checks=0,orders={};for(const a of U)for(const b of U){if(!T.has(key(Q(a,b))))throw Error([a,b,Q(a,b)]);checks++;}
for(const a of U){
 let b=id,n=0;do{b=Q(a,b);n++;if(n>120)throw Error('order');}while(key(b)!==key(id));
 orders[n]=(orders[n]||0)+1;
 if(n===2&&key(a)!==key(z))throw Error('involution');
}
const A=U.find(a=>{let b=id;for(let i=0;i<5;i++)b=Q(a,b);return key(b)===key(z)&&key(a)!==key(z);});
const inverse=[A[0],...A.slice(1).map(neg)];
const b=U.find(b=>key(Q(b,b))===key(z)&&key(Q(b,A))===key(Q(inverse,b)));
if(!b)throw Error('binary dihedral');
console.log({checks,orders});
```
