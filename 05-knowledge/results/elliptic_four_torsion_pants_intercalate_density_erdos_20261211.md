# Four-point elliptic seams: the same Frobenius counts can give 4 or 12 rectangles

**PROVED.** On the single curve \(E:y^2=x^3-x+1\), both \(C_4\) and \(C_2^2\) occur as the four rational points of \(E[4]\) over positive-density sets of good primes, even with the same Frobenius trace and determinant modulo four. Their marked addition tables give respectively four and twelve intercalates, and eight and zero ordered three-term progressions with three distinct points. The two arithmetic outcomes have unconditional prime densities \(1/4\) and \(1/16\). This is a finite relative-torsion test for which data an arithmetic seam must retain, not a proof of qualitative Roth or a construction of an absolute shtuka.

## 1. The actual four-division group

The polynomial \(X^3-X+1\) is irreducible over \(\mathbb Q\) by the rational-root test and has discriminant \(-23\). Its splitting field \(K\) therefore has group \(S_3\) and unique quadratic subfield \(\mathbb Q(\sqrt{-23})\). Write the three roots as \(e_1,e_2,e_3\). The [standard four-division formula, Theorem 3.1(2)](https://arxiv.org/html/2210.06645#S3.Thmtheorem1), gives
\[
 \mathbb Q(E[4])=K(i,\sqrt{e_1-e_2},\sqrt{e_2-e_3},\sqrt{e_3-e_1}).
\]
For clarity the local square-class calculation can be done without curve database labels. Modulo 23 the cubic has a double root at 13 and simple root at 20. Over \(\mathbb Q_{23}\), the simple root lifts and the other two form a quadratic factor. The resultant with the simple factor is a unit, so that quadratic has discriminant of valuation one. Its splitting field is ramified quadratic, and the coalescing root difference has normalized valuation one there. The other two root differences are units. Conjugating the prime of \(K\) over 23 isolates each pair in turn. Any product of the four proposed square classes with even valuation everywhere must therefore use none of the three differences. The remaining \(-1\) is not a square in \(K\), by its unique quadratic subfield. The four square classes are independent, and \([\mathbb Q(E[4]):\mathbb Q]=6\cdot16=96\), the full order of \(\mathrm{GL}_2(\mathbb Z/4)\).

## 2. Exact Frobenius classes without Sato–Tate input

At a good prime \(p\ne2,23\), put \(G_p=E(\mathbb F_p)[4]\), the fixed subgroup of its Frobenius matrix \(M\) on \((\mathbb Z/4)^2\). Here \(a_p=p+1-\#E(\mathbb F_p)\) is the trace and \(p\) is the determinant, reduced modulo four.

* If \(M\bmod2\) has order three, \(M-I\) is invertible and \(G_p=0\). There are 32 such lifts.
* If \(M\bmod2=I\), write \(M=I+2A\), \(A\in\mathrm{Mat}_2(\mathbb F_2)\). Writing \(d=\dim\ker A\), the fixed group is \(C_4^d\times C_2^{2-d}\). Counts for \(d=0,1,2\) are \(6,9,1\): six invertible matrices, nine rank-one matrices, and the zero matrix.
* For the three mod-two transvections, it suffices to take lifts of \(\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)\) by conjugation. Write the lift as \(\left(\begin{smallmatrix}1+2a&1+2b\\2c&1+2d\end{smallmatrix}\right)\) with bits \(a,b,c,d\). Then \(M-I\) has a unit entry and determinant \(2c\) modulo four. Thus \(c=0\) gives \(C_4\) and \(c=1\) gives \(C_2\). Each has 24 lifts across the three transvections.

These are conjugacy-invariant conditions, so Chebotarev gives their natural densities among primes by division by 96. Even after fixing \(a_p\equiv2\), \(p\equiv1\pmod4\), both four-point types occur: the transvection lifts require \(a=d,c=0\), giving 12 matrices in total, and four invertible \(A\) with trace zero give the \(C_2^2\) type. In fact \(\left(\begin{smallmatrix}3&1\\0&3\end{smallmatrix}\right)\) and \(3I\) have the same characteristic polynomial and four fixed points modulo four but their fixed groups are different. Within this trace/determinant stratum and conditional on exactly four fixed points, the density split is **3:1**.

## 3. A four-report comparison and a three-point progression test

Use the marked triangle \(x+y+z=0\) with palette an abelian group \(G\). A four-report rectangle takes two distinct first labels and two distinct second labels. Count a rectangle when the third labels form a checkerboard: the two diagonal reports agree at the third port, and the two off-diagonal reports agree there. This is the usual Latin square intercalate, not a pair of different two-report banks with the same marginals.

If the first and second differences are \(d,e\ne0\), the two equalities are \(d+e=0,\ d=e\). Thus \(d=e\) is a nonzero element of \(G[2]\). Conversely each such \(d\), one coset of \(\langle d\rangle\) for the first port and one for the second, gives a unique rectangle. The number is
\[
 R(G)=(|G[2]|-1)|G|^2/4.
\]
The count of ordered three-term progressions with three distinct entries is \(P(G)=|G|(|G|-|G[2]|)\), since \(x,x+d,x+2d\) are all distinct precisely when \(2d\ne0\). Thus for a *fixed* palette size the two statistics read the same hidden datum, but in opposite directions.

| \(G_p\) | matrices out of 96 | \((a_p,p)\equiv(2,1)\) out of 20 | \(R(G_p)\) | \(P(G_p)\) |
| --- | ---: | ---: | ---: | ---: |
| trivial | 32 | 0 | 0 | 0 |
| \(C_2\) | 24 | 0 | 1 | 0 |
| \(C_4\) | 24 | 12 | 4 | 8 |
| \(C_2^2\) | 6 | 4 | 12 | 0 |
| \(C_4\times C_2\) | 9 | 3 | 48 | 32 |
| \(C_4^2\) | 1 | 1 | 192 | 192 |

The ratio \(4\) to \(12\) here is for explicitly defined rectangles, not an identification with the separate tournament perspective counts. This exhibits a defect of forgetting the marked doubling map even if both the scalar Frobenius coefficients and the fixed-point count are retained. It also explains why this dyadic seam is a *negative control* for the odd-order Roth bridge: removing progressions with coincident endpoints destroys all progressions on the Klein palette. At odd order, doubling has no such kernel and this particular contrast disappears. The existing [relative elliptic-torsion progression chart](frobenius_boundary_runs_torsion_roth_erdos_20261211.md) treats an odd torsion direction instead.

## Exact replay

The matrix enumeration and a separate finite-field loop check 302 good primes (through 2,000 plus \(65,537\)), 2,231 intercalates and 1,816 ordered distinct progressions. The five known Fermat primes give palettes respectively trivial, \(C_4\), \(C_2\), trivial, \(C_2\) at \(3,5,17,257,65,537\). They do not exhaust the Frobenius types and no completeness of the Fermat-prime list is assumed. The prime densities come from the full division group, not these finite counts.

```js
const cf=(x,p)=>((x%p)+p)%p;
const counts={},stratum={},type=(n,t)=>n+":"+t;
const ck=x=>{if(!x)throw Error("mismatch")};
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++){
 const det=cf(a*d-b*c,4);if(det%2===0)continue;
 let n=0,t=0;
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(cf((a-1)*i+b*j,4)===0&&cf(c*i+(d-1)*j,4)===0){n++;if(i%2===0&&j%2===0)t++;}
 const k=type(n,t);counts[k]=(counts[k]??0)+1;
 if(det===1&&cf(a+d,4)===2)stratum[k]=(stratum[k]??0)+1;
}
const exact={"1:1":32,"2:2":24,"4:2":24,"4:4":6,"8:4":9,"16:4":1};
for(const k in exact)ck(counts[k]===exact[k]);
const isP=p=>{for(let d=2;d*d<=p;d++)if(!(p%d))return false;return p>1;};
const bins={},bins2={};let fields=0,intercalates=0,aps=0;const fermat={};
for(const p of [...Array.from({length:999},(_,i)=>2*i+3),65537])if(p!==23&&isP(p)){
 const O=null, sq=Array.from({length:p},()=>[]);
 for(let y=0;y<p;y++)sq[(y*y)%p].push(y);
 const pts=[O];for(let x=0;x<p;x++)for(const y of sq[cf(x*x*x-x+1,p)])pts.push([x,y]);
 const inv=z=>{let w=1;for(let n=p-2;n;n>>=1,z=z*z%p)if(n&1)w=w*z%p;return w;};
 const add=(A,B)=>{
  if(A===O)return B;if(B===O)return A;
  const [x,y]=A,[u,v]=B;if(x===u&&cf(y+v,p)===0)return O;
  const l=cf((x===u?(3*x*x-1)*inv(cf(2*y,p)):(v-y)*inv(cf(u-x,p))),p);
  const t=cf(l*l-x-u,p);return [t,cf(l*(x-t)-y,p)];
 };
 const dbl=A=>add(A,A), G=pts.filter(A=>dbl(dbl(A))===O), n=G.length,t=G.filter(A=>dbl(A)===O).length,k=type(n,t);
 ck(k in exact);bins[k]=(bins[k]??0)+1;fields++;
 const eq=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
 let c=0,u=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)
  if(eq(add(G[i],G[a]),add(G[j],G[b]))&&eq(add(G[i],G[b]),add(G[j],G[a])))c++;
 for(const A of G)for(const D of G)if(dbl(D)!==O){const B=add(A,D),C=add(B,D);ck(!eq(A,B)&&!eq(A,C)&&!eq(B,C));u++;}
 ck(c===n*n*(t-1)/4&&u===n*(n-t));intercalates+=c;aps+=u;
 const a=cf(p+1-pts.length,4);
 if(p%4===1&&a===2)bins2[k]=(bins2[k]??0)+1;
 if([3,5,17,257,65537].includes(p))fermat[p]={type:k,points:pts.length,traceMod4:a,rectangles:c,AP3:u};
}
console.log({counts,stratum,fields,bins,bins2,intercalates,aps,fermat});
```
