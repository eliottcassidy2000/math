# All scalar Smith tests miss a Witt-digit Frobenius obstruction in dimension three

This follows the [field graph-pencil rank gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a0c3e0ae3926f0a092fcc680abf9f145145cf241/sources/frobenius-graph-pencils-sharp-jordan-lift-depth.md), the [Kronecker jet repair over a field](https://github.com/eliottcassidy2000/math/blob/6c5b8854643aa7a421bc74a51ffe923d97d1358a/research/frobenius-linear-relations-kronecker-jet-descent.md), and the [named image-height test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/24726a7140325b981bb5286cf9dd5a4b50a03e97/sources/littlewood-frobenius-polarized-one-mark-height-depth.md). This note considers a lift to a two-digit ring, not the source's field-valued axiom. Background on the harder full orbit problem: [Prasad–Singla–Spallone](https://arxiv.org/abs/1212.6157) and [Avni–Onn–Prasad–Vaserstein](https://arxiv.org/abs/0708.1608).

## Sharp claim

Let K be a perfect field of characteristic p and R=W₂(K). For any nonzero w∈K use the graph of

    A_w = E12 + p E23 + p[w] E31.

For all w≠0 the characteristic polynomial is T³, and for each individual polynomial f∈R[T] the Smith types of f(A_w) are the same for every w. Therefore even testing every shifted scalar jet at every parameter in W₂(overline F_p) cannot distinguish A_w from its coefficient Frobenius twist. Here a block-bidiagonal graph jet with unit subdiagonal is Smith-equivalent to identity factors plus (A_w−λI)^j: eliminate along the unit subdiagonal, which recursively gives the jth return. Despite those agreements the graphs are equivalent in a common internal frame **iff their w agree**.

## The divided-square return recovers the missing scalar

Set N=A_w mod p=E12, and set C=(A_w²)/p mod p. The latter is intrinsic: multiplication by p identifies the residue module with the ideal pR, and A_w² lies in that ideal. Direct multiplication gives

    C = E13 + w E32,       C² = w N.

Both N and C transform by the same reduced conjugation, so the coefficient in the last equality is intrinsic. This is also a three-step mixed-precision return: C has a chain e2 → w e3 → w e1, and N names its endpoint map. Simply taking ranks of C and C² would again miss w. Equivalently, the determinant of *any* lift of A_w to W₃(K) is p²[w] there. Changes of lift contribute p² times minors divisible by p, so this divided determinant is well defined; common conjugation preserves it. If w lies outside F_p, no conjugate graph is defined over W₂(F_p), even after extending scalars to the algebraic closure. On this particular family, w∈F_p is also sufficient by the displayed model.

## Why the full scalar polynomial bank is blind

Here A_w³=0, so take f(X)=a+bX+cX². A Smith type is the count of units, copies of p, and zeros. If a is a unit, f(A_w) is invertible. If a is a nonunit and b is a unit, set λ=−a/b∈pR; λ²=0, and factor f(A_w)=(A_w−λI)(bI+c(A_w+λI)). The second factor is invertible by reduction. The first has one unit pivot N; on the complementary rows and columns its divided residual matrix has the form

    [ 0   1 ]
    [ w  -λ/p ],

so it always has type (1,p,p). If both a,b∈pR, write f(A_w)=p(αI+βN+γC) via the residue identification, where γ=c mod p. In the order e1,e3,e2 the displayed matrix in parentheses is triangular, invertible for α≠0. When α=0, it has rank two for γ≠0 (both consecutive chain arrows are nonzero), one for γ=0≠β, and zero otherwise. All cases are independent of w. The polynomial tests here include arbitrary coefficients, not just coefficients fixed by Frobenius.

## Why dimension three is least

Over the algebraically closed residue field, a nonscalar two-by-two reduction is cyclic, so a lift of a cyclic vector gives a companion basis over R; its characteristic polynomial then determines the lift. If the reduction is scalar, Frobenius-invariant characteristic polynomial first forces that scalar λ₀ to be fixed (there is only one residual root). Subtract its fixed Teichmüller lift; the matrix is pB for a residue-field matrix B. Smith tests at λ=[λ₀]+p[μ] read rank(B−μI) for every μ. In dimension two the ranks determine the similarity type of B: two distinct roots give the two eigenspaces, and a single root has either one block or two. Rank equality for the matrices versus the twist makes this type Frobenius-invariant, and companion/Jordan blocks over the base field realize it. Dimension one follows directly from the characteristic polynomial. For the noncyclic residual case at dimension three, the extra mixed-precision observation really is required by this example; it is not a cutoff on the depth of ordinary scalar tests.

## Archive transfer and scope

The [marked height paper](https://github.com/eliottcassidy2000/absolute-shtuka/blob/24726a7140325b981bb5286cf9dd5a4b50a03e97/sources/littlewood-frobenius-polarized-one-mark-height-depth.md) names the input relative to its image flag. Here the named object is a map, N. The [shared-clock bipartite-margin note](https://github.com/eliottcassidy2000/abstract-structures/blob/e505c081a8a90b0a2d499bef9d4d4bf539e49408/abstract-concepts/gilbreath-shared-clock-bipartite-girth-margins.md) distinguishes margins from the full circulation; here the two reports have the same scalar margins but the composed arrows retain their product. The [convergent-shell register](https://github.com/eliottcassidy2000/math/blob/47a605a261fe83f3ac84713278705c53a02fbebc/research/weil-gilbreath-convergent-shell-reversed-phase-law.md) recovers a coupled label only when the extra integer coordinate is retained. These are structural analogies, not implications across the problems. In particular this is not the claimed Frobenius comparison for the full absolute shtuka, nor a proof or disproof of any global axiom.

## Exact replay

W₂(F₄)= (Z/4)[ω]/(ω²+ω+1). Compare ω and ω². All 4096 coefficient triples give matching Smith types. In (units,p factors) coordinates the histogram is (0,0):4, (0,1):12, (0,2):48, (0,3):192, (1,2):768, (3,0):3072.

```js
const enc=(a,b)=>((a%4+4)%4)+4*((b%4+4)%4);
const add=(x,y)=>enc((x&3)+(y&3),(x>>2)+(y>>2));
const mul=(x,y)=>{const a=x&3,b=x>>2,c=y&3,d=y>>2;return enc(a*c-b*d,a*d+b*c-b*d)};
const neg=x=>enc(-(x&3),-(x>>2));
const unit=x=>Boolean(x&5), div2=x=>(x&2)/2+4*((x&8)/8);
const inv=x=>{for(let u=0;u<16;u++)if(mul(x,u)===1)return u;throw Error("nonunit")};
const times=(A,B)=>A.map((row,i)=>row.map((_,j)=>row.reduce((s,x,k)=>add(s,mul(x,B[k][j])),0)));
const split=A=>{let M=A.map(r=>r.slice()),u=0;
for(let k=0;k<3;k++){let pos=null;for(let i=k;i<3;i++)for(let j=k;j<3;j++)if(unit(M[i][j]))pos=[i,j];if(!pos)break;
let [i,j]=pos;[M[i],M[k]]=[M[k],M[i]];for(const r of M)[r[j],r[k]]=[r[k],r[j]];
let z=inv(M[k][k]);for(let i=k+1;i<3;i++){let f=mul(M[i][k],z);for(let j=k;j<3;j++)M[i][j]=add(M[i][j],neg(mul(f,M[k][j])));}u++;}
const N=M.slice(u).map(r=>r.slice(u).map(div2));let s=0;
for(let j=0;j<N.length;j++){let i=N.findIndex((r,i)=>i>=s&&r[j]);if(i<0)continue;[N[i],N[s]]=[N[s],N[i]];
let z=inv(N[s][j]);for(let i=s+1;i<N.length;i++){let f=mul(N[i][j],z);for(let l=j;l<N.length;l++)N[i][l]=add(N[i][l],mul(f,N[s][l]))&5;}s++;}return [u,s].join(",");};
const A=w=>[[0,1,0],[0,0,2],[mul(2,w),0,0]];
const x=A(4),y=A(15),xx=times(x,x),yy=times(y,y);
const h={};
for(let a=0;a<16;a++)for(let b=0;b<16;b++)for(let c=0;c<16;c++){
 const ev=(m,m2)=>m.map((r,i)=>r.map((z,j)=>add(i===j?a:0,add(mul(b,z),mul(c,m2[i][j])))));
 const p=split(ev(x,xx)),q=split(ev(y,yy));if(p!==q)throw Error([a,b,c,p,q].join(" "));
 h[p]=(h[p]||0)+1;
}
console.log(h);
```
