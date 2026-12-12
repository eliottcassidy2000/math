# The top voltage Smith reader lives on the quadric, not on the whole deck

For \(p\ge17\) and elementary deck rank three or four, the order-two directional packets in the [top Smith trace](https://github.com/eliottcassidy2000/math/blob/3a24134d6144d3a9548254f88aeaa43714016d20/05-knowledge/results/hadamard_doubled_triangle_top_smith_trace_20261212.md) **cancel exactly**. In particular they contribute to the tree valuation, but not to the highest elementary factor at all. Quotienting the two address spaces by the actual quadric and quartic relations lowers the universal top-count bound from 53 to at most **38** in rank three. In the nondegenerate rank-three degree-four-only case, two polynomial remainders in degrees eight and sixteen give an exact 15-dimensional reader, with no iteration over the prime field.

## Cancellation of order two

Use [Euler's log-coordinate form](https://app.slack.com/archives/C0CR5PHT4LR/p1797071599151429). An order-two packet contributes only to bidegree \((1,1)\), up to a common unit the symmetric tensor \(\ell\ell^\top/Q(\ell)\). Summing this over projective directions with \(Q\ne0\) is invariant under the orthogonal group; the tensor does not depend on rescaling \(\ell\).

For nondegenerate \(Q\), write \(A\) for the matrix of the quadratic form. The sum times \(A\) commutes with all reflections. Diagonal sign flips first make it diagonal in a diagonal basis for \(A\); reflecting in any nonisotropic line \(e_i+t e_j\), \(t\ne0\), then forces its two corresponding diagonal entries equal. There is always such a \(t\) at the stated primes. Thus it is scalar. Its trace is the number of directions off the quadric, which is zero modulo \(p\): the number of affine zeros of \(Q\) is zero mod \(p\), by summing \(1-Q^{p-1}\) in rank at least three and noting no monomial can reach degree \(p-1\) in every variable. Hence the number of projective zeros is 1 mod \(p\), just like the total number of projective directions. Since the rank is prime to \(p\), the scalar is zero.

If \(Q\) has a radical, choose one projective representative for each nonisotropic direction in the quotient. The projective lifts run through all affine values of the radical. Each tensor coordinate is a polynomial of degree at most two in any one such coordinate, whose sum is zero in the field. This proves cancellation also for a tangent three-row chart.

## Quotient by the geometric relations on each address

All remaining packets lie on \(Q=0\). In each positive degree the symmetric moment space therefore factors through homogeneous polynomials modulo \(Q\). In rank three, degree \(j\) now has at most \(2j+1\) coordinates; in rank four it has at most \((j+1)^2\). Any space of degree at least four can also discard multiples of \(P\): the smallest possible *even* total bidegree touching it is six, so only packets on \(P=0\) can contribute. In degree four this leaves eight coordinates for rank three and 24 for rank four. For rank three the intersection \(Q=P=0\) in the deck plane is finite: the ambient curve has the irreducible genus-three normalization from [the reciprocal-coordinate proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797070920771159), and its zero-coordinate boundary is finite. It cannot have a conic or line component in the plane; the only possible entire curve in a plane would be contained in a plane section of the quadric, of degree at most two.

For maximal packet order eight, the odd block is covered by the slots of degrees one and three on the two sides. The even block is covered by degree two on both sides with only the \(4\times4\) bidegree block remaining (here \(4\times4\) refers to degrees, not dimensions). The latter is supported on the \(N_8\) eighth-read directions in the plane or space. The same argument at lower orders gives:

| rank | highest order 4 | highest order 6 | highest order 8 |
|---:|---:|---:|---:|
| 3 | 11 | 23 | \(30+\min(8,N_8)\) |
| 4 | 17 | 42 | \(58+\min(24,N_8)\) |

All are upper bounds on the number of factors at the largest possible power \(p^r\). They do not infer the lower Smith layers from the tree count in rank four.

## Degree-four-only exact conic read

When the rank-three quadric is nondegenerate, parametrize its conic by \(\mathbb P^1\) over \(\mathbb F_p\), using a rational point. Assume there are no order-six or order-eight directions. In homogeneous conic coordinates let \(F\) be the binary octic obtained from the fourth determinant coefficient, and \(G\) the binary degree-12 sixth coefficient. Then \(F\) has no rational zero. In the rational pairing \(-[t^0](e^{\ell(g)t}-1)(e^{-\ell(h)t}-1)/D_\ell(t)\), row and column scalings can be dropped for rank. At bidegrees \((1,3),(3,1),(2,2)\) the remaining weight is \(1/F\); at \((1,1)\) it is \(-G/F^2\). Basis changes on the conic identify degrees one, two, three in addresses with binary forms of degrees two, four, six. Thus the odd block is \(3+7\) dimensional and the even block is 5 dimensional.

There is no need to sum over the \(p+1\) conic points. For either denominator \(f=F\) or \(F^2\), of degree \(d=8\) or 16 after dehomogenizing, and numerator \(h\) of degree at most \(d\), use
\[
b(t)\equiv h(t)/(t^p-t)\pmod{f(t)},\qquad\deg b<d .
\]
The denominator is invertible since \(f\) has no rational zero. At finite field values \((h-b(t^p-t))/f\) agrees with \(h/f\). It has degree at most \(p-1\) and its leading coefficient in that degree is \(-b_{d-1}/f_d\). Summation over the finite field and the point at infinity therefore gives the exact projective moment \((b_{d-1}+h_d)/f_d\). This uses polynomial modular powers and two Euclidean rings of fixed degree, not a search over addresses or directions.

For instance at \(p=23\), take the plane \(s=0\). The conic \(\sum u_i^2=0\) is parametrized by
\[
(u_1,u_2,u_3)=(17-2t+t^2,\ 34+t+2t^2,\ -136+8t^2).
\]
Here \(F=P/2\) and \(G=-R/20\), and the replay gives odd rank 6 and even rank 5. Hence there are **11 factors of \(23^3\)**. The mod-23 generator count is 792 and the tree valuation is 1151, giving the full factors \((23,23^2,23^3)\) with multiplicities **\((444,337,11)\)** in this plane.

## Replay for the conic example


```js

const p=23,m=x=>(x%p+p)%p,iv=x=>{for(let i=1;i<p;i++)if(m(x*i)===1)return i;throw Error("unit")};
const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a};
const add=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>m((a[i]??0)+(b[i]??0))));
const sc=(a,x)=>trim(a.map(t=>m(x*t)));
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=m(c[i+j]+a[i]*b[j]);return trim(c);};
const pw=(a,n)=>{let b=[1];for(let j=0;j<n;j++)b=mul(a,b);return b;};
const rem=(a,f)=>{a=trim(a.slice());while(a.length>=f.length){
 const q=m(-a.at(-1)*iv(f.at(-1))),k=a.length-f.length;
 for(let i=0;i<f.length;i++)a[i+k]=m(a[i+k]+q*f[i]);trim(a);
}return a;};
const ev=(a,x)=>a.reduceRight((s,t)=>m(x*s+t),0);
const B=[[17,-2,1],[34,1,2],[-17*8,0,8]].map(a=>a.map(m));
const S=B.map(a=>pw(a,2));if(S.reduce(add).length)throw Error("not conic");
const F=sc(add(add(mul(S[0],S[1]),mul(S[1],S[2])),mul(S[0],S[2])),iv(2));
const G=sc(mul(mul(S[0],S[1]),S[2]),-iv(20));
function calc(h,f){
 if(f.length-1!==8&&f.length-1!==16)throw Error("at infinity");
 const d=f.length-1, t=Array(p+1).fill(0);t[1]=p-1;t[p]=1;
 const l=rem(t,f),M=Array.from({length:d},(_,i)=>[...(Array(d).fill(0)),rem(h,f)[i]??0]);
 let a=l;for(let i=0;i<d;i++){for(let j=0;j<d;j++)M[j][i]=a[j]??0;a=rem([0,...a],f);}
 for(let i=0;i<d;i++){
  const j=M.findIndex((r,j)=>j>=i&&r[i]);if(j<0)throw Error("not invertible");[M[i],M[j]]=[M[j],M[i]];
  M[i]=M[i].map(x=>m(x*iv(M[i][i])));
  for(let j=0;j<d;j++)if(i!==j&&M[j][i]){const x=M[j][i];M[j]=M[j].map((y,k)=>m(y-x*M[i][k]));}
 }
 const algebra=m((M[d-1][d]+(h[d]??0))*iv(f[d]));
 let direct=m((h[d]??0)*iv(f[d]));for(let x=0;x<p;x++)direct=m(direct+ev(h,x)*iv(ev(f,x)));
 if(algebra!==direct)throw Error("sum");
 return algebra;
}

const mon=k=>[...Array(k).fill(0),1];
const t=Array.from({length:9},(_,k)=>calc(mon(k),F));
const u=Array.from({length:5},(_,k)=>calc(sc(mul(G,mon(k)),-1),pw(F,2)));
const E=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>t[i+j]));
const O=Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>i<3&&j<3?u[i+j]:i<3?t[i+j-3]:j<3?t[j+i-3]:0));
function rank(a){let k=0;for(let j=0;j<a[0].length;j++){let t=a.findIndex((r,i)=>i>=k&&r[j]);if(t<0)continue;[a[k],a[t]]=[a[t],a[k]];const v=iv(a[k][j]);for(let i=k+1;i<a.length;i++)if(a[i][j]){const q=m(a[i][j]*v);for(let h=j;h<a[0].length;h++)a[i][h]=m(a[i][h]-q*a[k][h]);}k++;}return k;}
if(rank(E)!==5||rank(O)!==6)throw Error('conic ranks');



```
