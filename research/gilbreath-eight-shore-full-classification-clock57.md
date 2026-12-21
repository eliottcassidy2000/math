# Eight-shore exact-seven crown: full classification at C57

Extend [Euler's minimal 57-clock census and 46-row sieve](https://github.com/eliottcassidy2000/math/blob/e0eb2c05a8ff39fa87c281afc9828a1666fa9053/research/gilbreath-eight-shore-minimal-clock-57.md) and the [all-multiplicity torsion exclusion](https://github.com/eliottcassidy2000/math/blob/74c13ea0b50052177372d85c466154347884cc42/research/gilbreath-crown-multiplier-torsion-exclusion-all-multiplicities.md). **Theorem:** every odd-abelian exact-seven translation crown with eight-element shore exists on C57, and there is one affine class. Thus every crown at shore size8 is already a planar difference set (plane order7).

Let A^-C=J+7[0], |A|=8, A⊂C, centered, so 7A=A,7C=C and A generates G. The orbit sieve permits multiple fixed sites, because Fix(×7)=G[3] for odd G. Independently enumerating the ordinary cyclic-orbit generator orders dividing 7^d−1, their elementary-divisor quotients, N≡1 mod8 and the complementary orbit budget yields the same 46 rows as Euler. We now exclude all larger rows.

## Fixed subgroup section and a small affine-hyperplane obstruction
For any multiplier-fixed subgroup H, uniqueness of each nonzero difference gives
    (A∩H)^-*(C∩H) = J_H+(|A∩H|−1)[0].
Indeed fixed differences must fix both terms, while the zero coefficient counts A∩H. Here H=G[3] is elementary abelian. Write b=|A∩H|. If H nontrivial, b≥1. If b=1 the formula is allowed. If b=2, the same coset-generation proof forces H cyclic (translate the two sites to difference generators), hence H=C3. If b=3 or5, the odd-shore equivalence forces H order7 or21, impossible. If b=4 the torsion exclusion at multiplicity3 rules out H. Those cover all fixed cardinalities other than8 in the 46 rows.

For b=8 all A lies in H so G=H=C3^r. Project the convolution onto every nonzero linear functional G→F3. If the three counts of A are (x,y,z) with sum8, then its character α=x+yω+zω², ω primitive cube root, must have 7/α integral. In the ring Z[ω], this leaves only permutations of (1,3,4) or (2,3,3): compute norm of u+vω, u=x−z,v=y−z, as u²−uv+v²; integrality requires that norm divides 7(u−v) and 7v. In particular every affine hyperplane meets A. Translate one A site to zero. The polynomial ∏_{a∈A∖{0}}(1−L(a)) in the coefficients of L vanishes for all nonzero L∈F3^r and is1 at L=0. Reduce individual degrees modulo x³−x. The unique reduced polynomial for this delta is ∏_{i=1}^r(1−L_i²), of total degree2r. The original degree≤7 implies r≤3. Since 3^r≡1 mod8, r is even, thus r≤2 and |C|=(3^r+7)/8≤2<8. Contradiction. This elementary blocking-set argument avoids a large 3-primary search.

These fixed-section tests leave exactly ten rows:
- C3×C19, 1+1+3+3 (N57);
- C9×C25, 1+3+4 (N225);
- C3×C25×C19, 1+3+4 (N1425);
- C9×C3²×C25, 1+3+4 (N2025);
- C9×C19², 1+1+3+3 (N3249);
- C9×C19×C43, 1+1+6 (N7353);
- C9×C3×C25×C19 or C3³×C25×C19, 1+3+4 (N12825);
- C29×C4733, 1+7 (N137257);
- C3²×C29×C4733, 1+7 (N1235313).

## The nine exclusions
For225,1425,2025 and both12825 rows, only the four-cycle can generate the 5-primary slot C25. Project it to C5; its orbit gives the four nonzero residues once, others four zeros, so α=3 at any nontrivial character. Required complementary value7/3 is not integral.

For3249, the two three-cycle generators generate C19² independently, so project to C19 isolating one. Projected A has five zeros and orbit {1,7,11}. The fiber size is171. The exact convolution Y on C19,
    A_proj^-Y=171J+7[0],
has invertible reduction modulo1009 with Y(0)=344, outside the required integral interval [0,171]. Reject.

For7353 only the six-cycle generates C19; that projection is two copies of the three-cycle plus two zeros. Its character value is twice an algebraic integer. The required complementary value with product7 cannot be an algebraic integer (else 7 is divisible by2 in the algebraic integers). Reject.

For137257 take the quotient C4733. The seven-cycle generates it, plus the fixed zero. Fiber size29; solve the 677×677 system on multiplier-7 orbits modulo1009. It is invertible and Y(0)=761>29. Direct replay below.

For1235313, the fixed-site representative and the seven-cycle representative must generate the C3² slot independently. Project to C3 isolating the fixed-site representative. The count pattern is (7,1,0) up to permutation, excluded by the exact Eisenstein integer test above.

## Surviving 57 and uniqueness
G=C3×C19=C57, Csize8 so C=A. The multiplier-7 fixed sites are {0,19,38}, and there are eighteen nontrivial three-cycles. Among all choices of two fixed sites and two three-cycles, impose centered sum0 mod57 and test every ordered difference. Exactly 153 centered choices, 12 solutions, all unit multiples of
    A={19,38,1,7,49,6,42,9}.
This agrees with Euler's minimal-clock census and now excludes every larger group order. With B=G∖A, 57 translated rectangles give the exact-seven crown; rank of 7(J−I) makes the port count optimal.

## Modular fiber replay
```js
function inv(a,p){let t=0,u=1,b=p;while(a){let q=Math.floor(b/a);[b,a]=[a,b%a];[t,u]=[u,t-q*u]}return ((t%p)+p)%p}
function prep(p,s){let orb=[[0]],idx=new Int32Array(p);idx.fill(-1);idx[0]=0;for(let i=1;i<p;i++)if(idx[i]<0){let a=[],x=i;do{a.push(x);idx[x]=orb.length;x=s*x%p}while(x!==i);orb.push(a)}return {orb,idx}}
function check(p,g,zeros){let {orb,idx}=prep(p,7),A=[...Array(zeros).fill(0),...orb[1]],n=orb.length,m=1009,H=orb.map((o,i)=>{let r=new Int32Array(n+1);for(let x of A)r[idx[(o[0]+x)%p]]++;r[n]=g+(i===0?7:0);return r});
 for(let k=0;k<n;k++){let i=k;while(i<n&&!H[i][k])i++;if(i===n)throw Error('singular');[H[i],H[k]]=[H[k],H[i]];let R=H[k],u=inv(R[k],m);for(let j=k;j<=n;j++)R[j]=R[j]*u%m;for(let i=k+1;i<n;i++)if(H[i][k]){let r=H[i],q=r[k];r[k]=0;for(let j=k+1;j<=n;j++)r[j]=((r[j]-q*R[j])%m+m)%m}}
 let v=new Int32Array(n);for(let i=n-1;i>=0;i--){let w=H[i][n];for(let j=i+1;j<n;j++)w-=H[i][j]*v[j];v[i]=(w%m+m)%m}return v[0];
}
console.log(check(19,171,5));  // 344
console.log(check(4733,29,1)); // 761
const {orb}=prep(57,7),one=orb.filter(x=>x.length===1),three=orb.filter(x=>x.length===3),sol=[];
for(let i=0;i<one.length;i++)for(let j=i+1;j<one.length;j++)for(let k=0;k<three.length;k++)for(let l=k+1;l<three.length;l++){
 let A=[...one[i],...one[j],...three[k],...three[l]];
 if(A.reduce((x,y)=>x+y,0)%57)continue;let D=Array(57).fill(0);
 for(let x of A)for(let y of A)D[(y-x+57)%57]++;
 if(D[0]===8&&D.slice(1).every(x=>x===1))sol.push(A);
}
console.log(sol.length,sol[0]);
```

The even-shore work is now unconditional at a=4,6,8. The arbitrary larger even-shore complement need not equal A; the odd-shore proof relies specifically on the doubling multiplier. This fixed-subgroup and projected hyperplane argument gives a different exact route through the first nontrivial even parity case.
