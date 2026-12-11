# Prime-to-characteristic tournament symmetries can still cost observers

The protected-axis argument for abelian translations separates an abelian p-primary part P from a prime-to-p part. If the latter is **nonabelian**, it leaves an additional exact cost: the largest dimension of one of its irreducible representations. This gives a concrete tournament example in characteristic two, even though the protected group has odd order.

## Observer theorem

Let Γ=P×H act freely on field-word sites, with P an abelian p-group of exponent N, and H of order prime to the characteristic p of a field K. Assume K splits H. Let d_* be the largest dimension of an irreducible K-representation of H. Every Γ-equivariant linear update that permits full temporal tomography needs at least
`(|P|/N) d_*`
simultaneous K-valued linear observers. If K has enough distinct nonzero eigenvalues to index the irreducibles of H, this bound is achieved by an invertible update. With P trivial the factor |P|/N is one.

To see this, write R=K[P] and let s be the number of free Γ-orbits of sites. In a split H-component of irrep dimension d, the site space is U⊗R^(sd), with H acting on U. The update is I⊗A for an R-linear matrix A on that multiplicity module. After extending scalars if necessary, a generalized eigenspace of A is a direct summand over R, hence free, say of rank b. Subtract its eigenvalue. The resulting nilpotent operator has characteristic polynomial X^b with lower coefficients in the augmentation ideal modulo that ideal. In R every augmentation element has N-th power zero (use the commuting cyclic p-power variables and Frobenius), so the Cayley–Hamilton identity raised to the N-th power bounds all Jordan lengths by bN. The multiplicity space of that eigenvalue has K-dimension b|P| and therefore at least |P|/N Jordan blocks. The untouched factor U repeats each block d times. Any set of observers that is injective on the entire time history must already be injective on each eigenspace, where all temporal reads are scalar multiples of their first reads. Passing to a splitting extension preserves all observability ranks. This proves the lower bound.

For sharpness write P=C_N×P'. Over K[C_N]=K[z]/z^N, a companion clock in sd slots with equation X^(sd)=z gives one nilpotent chain of length sdN on each P' slice. Put the same clock in every slice; this clock is R-linear. Add a distinct nonzero eigenvalue for each H-irrep. This is reversible and produces exactly (|P|/N)d blocks at that eigenvalue. Choose one cyclic observer per chain, merging across distinct eigenvalues by the coprime minimal polynomials. No claim of strict locality is made here, and the observers need not be a single prescribed Nim contraction.

## A 27-vertex tournament test

Use the Heisenberg group H of triples (x,y,z) over F₃ with product (x+x',y+y',z+z'+xy'). Orient a Cayley tournament by selecting those nonidentity differences whose first nonzero coordinate is one. Taking inverse reverses that first nonzero entry, so this really is a tournament; all left translations preserve it. Its group order 27 is prime to the characteristic of the width-four Nim field F₁₆.

Over F₁₆, choose ω of order 3. The nine linear characters are ω^(ax+by). The two remaining irreps have dimension three: for k=1,2 take the matrices ω^(kz) Q^y P^x, where P e_j=e_(j−1), Q e_j=ω^(kj)e_j. Their group law follows from P Q=ω^k Q P; the simple Q eigenspaces are permuted transitively by P, so they are irreducible. Their center characters distinguish them, and the degrees squared sum to 27, exhausting the split group algebra. Therefore **three observers are necessary**, even though the protected translations are prime to two.

Three observers also recover all 27 field words in exactly nine reads each. Give each of the eleven Fourier blocks a different nonzero eigenvalue, with one size-three Jordan block on the multiplicity side of each three-dimensional irrep. Assign each observer one of the three row chains from both of those irreps, plus three of the nine scalar characters. It now sees a cyclic nine-dimensional sum of pairwise coprime primary blocks. The first nine reads on each sum recover it. The bound of nine time slots is also forced by dimension. In tournament language, the extra data are controlled by the irreducible symmetries of a **specified action**, which the bare unlabelled tournament count does not record.

## Replay

The code checks the Cayley skew choice, 1,458 representation products in F₁₆, the invertible rank-27 Fourier transform, and chronological ranks 3,6,…,27 in the three-observer construction. The field is given in a polynomial basis isomorphic to the width-four Nim field; none of the claims depends on a basis choice.

```js
console.log((function(){
const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&16)a^=19;}return z;};
const pow=(a,k)=>{let x=1;for(let i=0;i<k;i++)x=mul(x,a);return x;};
const om=pow(2,5),omega=k=>pow(om,(k%3+3)%3);
const V=[];for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)V.push([x,y,z]);
const inv=([x,y,z])=>[(3-x)%3,(3-y)%3,(9-z+x*y)%3];
const group=([x,y,z],[a,b,c])=>[(x+a)%3,(y+b)%3,(z+c+x*b)%3];
for(const x of V)if(x.some(Boolean)){
 if(x.find(Boolean)===inv(x).find(Boolean))throw Error("tournament skew");
}
const lin=V.slice(0,9).map((_,i)=>[(i/3)|0,i%3]);
const rms=([x,y,z],k)=>Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>i===(j+3-x)%3?omega(k*(z+y*i)):0));
for(const g of V)for(const h of V)for(const k of [1,2]){
 const A=rms(g,k),B=rms(h,k),C=rms(group(g,h),k);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(C[i][j]!==A[i].reduce((x,y,l)=>x^mul(y,B[l][j]),0))throw Error("group law");
}
function rk(A){
 A=A.map(z=>[...z]);let c=0;
 for(let j=0;j<A[0].length;j++){
  const i=A.findIndex((z,k)=>k>=c&&z[j]);if(i<0)continue;
  [A[c],A[i]]=[A[i],A[c]];const z=pow(A[c][j],14);
  A[c]=A[c].map(x=>mul(x,z));
  for(let k=c+1;k<A.length;k++)if(A[k][j]){const g=A[k][j];A[k]=A[k].map((x,l)=>x^mul(g,A[c][l]));}
  c++;
 }
 return c;
}
const ft=([x,y,z])=>[...lin.map(([a,b])=>omega(a*x+b*y)),...rms([x,y,z],1).flat(),...rms([x,y,z],2).flat()];
const A=V.map(ft);
const read=a=>[0,1,2].map(i=>a[i]^a[i+3]^a[i+6]^a[9+3*i]^a[18+3*i]);
const next=a=>a.map((x,i)=>i<9?mul(i+1,x):mul(i<18?10:11,x)^((i-9)%3===2?0:a[i+1]));
const obs=A.map(x=>{const v=[];for(let h=0;h<9;h++){v.push(...read(x));x=next(x);}return v;});
const ranks=Array.from({length:9},(_,i)=>rk(obs.map(y=>y.slice(0,3*(i+1)))));
if(rk(A)!==27||ranks.some((v,i)=>v!==3*(i+1)))throw Error("rank");
return {fourierRank:rk(A),compatibilityChecks:2*V.length**2,temporalRanks:ranks};
})());
```
