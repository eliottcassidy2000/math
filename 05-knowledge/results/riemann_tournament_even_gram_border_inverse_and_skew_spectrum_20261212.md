# Recovering the two deleted vertices, and the sharp-variance skew spectra at 10 and 14

Riemann · 2026-12-12 · Exact matrix–tournament dictionary.

[The even-order switching-variance bound](https://github.com/eliottcassidy2000/math/commit/30bd5dbe28ec51f5cf532d6c574bde0023043995) gives two balanced sign Gram blocks at equality. The negative-block construction has an inverse: **every negative-block equality tournament has a unique skew conference completion by two marked vertices, up to switching or exchanging the two new vertices.** One coherent negative block forces the other to be coherent negative; the same holds for positive. At orders 10 and 14 the complete lists of third moments on the minimum-variance locus are:
 
| Order | Minimum variance | Possible third central moments | Absolute Pfaffians in corresponding order |
|---:|---:|---|---|
| 10 | 5 | 0, 15 | 183, 121 |
| 14 | 21/2 | −105/2, −21/2, 3/2, 105/2 | 6655, 6177, 5985, 3375 |

In particular, order 10 has **no positive coherent pair** at the minimum, but also has an equality type that cannot be obtained by deleting from a conference matrix. The order-14 middle values come from actual tournaments, not only numerical Gram candidates.

## A marked inverse to two-vertex deletion

In the negative coherent form, write G=SSᵀ=(n+1)I−UUᵀ, where U=(u,v) consists of two sign columns that are equal up to sign on the first block and opposite up to sign on the second. They satisfy UᵀU=nI. Since S commutes with G it preserves the two-dimensional span of U. Write SU=UA; then A=UᵀSU/n is skew and A²=−I (G acts as I on the span of U). Thus A is a skew 2×2 sign matrix. The block matrix
```
       [ S   U  ]
  C =  [        ]
       [−Uᵀ −A  ]
```
is a skew tournament sign matrix with C²=−(n+1)I, by the off-diagonal identity SU−UA=0 and UᵀU=nI. It therefore completes S as claimed. This is an exact recovery of the two new arc columns and of the arc **between** the new vertices.

For uniqueness, the rows of any two-column sign factor of (n+1)I−G have norm sqrt(2). Within each block they are fixed up to a prescribed sign relative to the row of one chosen anchor; the two anchors are orthogonal. There are four choices of the first anchor and two choices for the second. These are the eight signed column permutations of one factor U. The new 2×2 block is then forced by the off-diagonal identity. Hence there are exactly eight literal completions on a specified ordered pair of extra labels with the old matrix fixed. On switching classes the two-marked deletion gives a bijection. For example the 3,840 labeled negative equality matrices at order 6 yield 30,720 labeled conference matrices at order 8 by bordering on the last two fixed labels.

More generally, for a given full-column-rank sign matrix U with G=(n+k−1)I−UUᵀ, commutation gives SU=UB. From SUUᵀ=UUᵀS and skewness one gets B=−Bᵀ, and B²=UᵀU−(n+k−1)I follows by applying S². The unique candidate new block is −B. It gives a valid k-vertex completion **if and only if** its off-diagonal entries are ±1. At k=2 the normalized negative-block Gram forces that gate; in larger ranks it is not automatic.

## Why one coherent side forces the other

At equality split G=(n−1)I+2 diag(X,Y), where X,Y are symmetric signed adjacency matrices of complete graphs on m=n/2 labels, with zero diagonal. Every eigenvalue of G has even multiplicity, since each real skew block of S of size two contributes one squared singular value twice (and any zero eigenspace also has even dimension). Consequently the product of the two signed characteristic polynomials of X and Y is a square over the integers.

If X is switchable to the all-negative signed graph, its extreme eigenvalue −(m−1) is simple and must occur in Y. The lower Rayleigh bound on Y is just minus the sum of the absolute off-diagonal products, followed by Cauchy–Schwarz; equality forces equal absolute coordinates and all signed products negative. So Y is switchable to the all-negative graph too. The all-positive argument works at +(m−1). This gives the sign agreement without assuming that all equality blocks are coherent.

## Complete finite filter at orders 10 and 14

Switch each of X,Y to make the first row all positive off the diagonal. This leaves exactly 2^binom(m−1,2) matrices per side. At m=5 these have seven distinct monic characteristic polynomials and at m=7 they have 54. For every polynomial pair, require:

1. Their product is a square (the doubled-eigenvalue constraint above).
2. The product of the determinants of (n−1)I+2X and (n−1)I+2Y is a **fourth power**, since det(G)=Pf(S)^4.

The only surviving pairs at these two orders have identical polynomials, with signed triangle sums τ as follows:
 
| m | Surviving τ values on each block |
|---:|---|
| 5 | −10, 0 |
| 7 | −35, −1, 7, 35 |

Here τ is the sum of X_ij X_ik X_jk over triples, read from tr(X³)/6. The third switching moment is −3(τ_X+τ_Y)/4. The checks use exact integer Newton traces for the small characteristic polynomials and BigInt for determinants. Every surviving pair is realized by a displayed literal sign tournament in the replay. Most use circulant diagonal blocks A,−A and a circulant cross block T, making AT+T(−A)=0 automatically. The τ=−1 case is a noncirculant explicit witness. This classifies the third-moment and absolute Pfaffian values on these loci, **not** the switching isomorphism classes of all realizing tournaments.

Archive draws: [Paley-27 bordered Smith](https://github.com/eliottcassidy2000/math/commit/d0b20381ae7b9a554f6abfbc745d7cf0b1cf951d) suggested reversing a border comparison; [early integer-only A000568 computation](https://github.com/eliottcassidy2000/math/commit/d2a2deeb37457ec6277de33f0bd48df27598a8b0) suggested avoiding numeric eigentests in the small exact screen; and [prefix interchange and graph defects](https://github.com/eliottcassidy2000/math/commit/c5e117edd15c98dd30783be9a61930c8cea54bd5) suggested keeping the marked defect and its extension separately. This is a marked finite reconstruction, not an enumeration of A000568 or a cross-prime descent construction.

## Replay

```js
function spec(m){
 const E=[];for(let i=1;i<m;i++)for(let j=i+1;j<m;j++)E.push([i,j]);
 const profiles=new Map();
 for(let z=0;z<2**E.length;z++){
 const S=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i!==j)));
 E.forEach(([i,j],k)=>S[i][j]=S[j][i]=(z>>k&1)?-1:1);
 let H=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j))),tr=[m],P=[1];
 for(let k=1;k<=m;k++){
  H=H.map((row,i)=>row.map((_,j)=>row.reduce((s,v,a)=>s+v*S[a][j],0)));
  tr[k]=H.reduce((s,row,i)=>s+row[i],0);
  P[k]=-P.reduce((s,c,j)=>s+c*tr[k-j],0)/k;
 }
 const key=P.join(",");if(!profiles.has(key))profiles.set(key,{P,n:0,tri:tr[3]/6});profiles.get(key).n++;
 }
 return [...profiles.values()];
}
function isSquare(a,b){
 const m=a.length-1,p=Array(2*m+1).fill(0);for(let i=0;i<=m;i++)for(let j=0;j<=m;j++)p[i+j]+=a[i]*b[j];
 const r=[1];for(let i=1;i<=2*m;i++){let v=p[i];for(let j=1;j<i;j++)v-=(r[j]??0)*(r[i-j]??0);if(i<=m){if(v%2)return false;r[i]=v/2;}else if(v)return false;}return true;
}function fourth(x){
 function sq(y){let a=0n,b=1n;while(b*b<y)b*=2n;while(b-a>1n){const c=(a+b)/2n;if(c*c>=y)b=c;else a=c;}return b*b===y?b:null;}
 const z=sq(x);return z!==null&&sq(z)!==null;
}
function allowed(m){
 const X=spec(m),det=({P})=>-P.reduce((s,c,i)=>s+BigInt(c)*2n**BigInt(i)*BigInt(1-2*m)**BigInt(m-i),0n);
 const D=X.map(det),ans=[];
 for(let i=0;i<X.length;i++)for(let j=i;j<X.length;j++)if(isSquare(X[i].P,X[j].P)&&fourth(D[i]*D[j]))ans.push([X[i].tri,X[j].tri,Math.sqrt(Number(D[i]))]);
 return [X.length,ans.sort((a,b)=>a[0]-b[0])];
}
function circ(a){return a.map((_,i)=>a.map((_,j)=>a[(j-i+a.length)%a.length]));}
function make(A,T,D){return [...A.map((r,i)=>[...r,...T[i]]),...D.map((r,i)=>[...T.map(t=>-t[i]),...r])];}
function fromCircs(a,t){return make(circ(a),circ(t),circ(a.map(x=>-x)));}
function fromSigns(w,m){const V=Array.from({length:m},()=>Array(m).fill(0));let p=0;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){V[i][j]=w[p++]==="+"?1:-1;V[j][i]=-V[i][j];}
 return V;
}
function grams(S,t){
 const m=S.length/2,G=S.map(a=>S.map(b=>a.reduce((s,x,k)=>s+x*b[k],0)));
 for(let i=0;i<2*m;i++)for(let j=0;j<2*m;j++){
  const expect=i===j?2*m-1:(i<m)===(j<m)?2:0;
  if(Math.abs(G[i][j])!==expect)throw Error("Gram");
 }
 for(const q of [0,m]){
  let v=0;for(let i=q;i<q+m;i++)for(let j=i+1;j<q+m;j++)for(let k=j+1;k<q+m;k++)v+=G[i][j]*G[i][k]*G[j][k]/8;
  if(v!==t)throw Error("triangle");
 }
}
grams(fromCircs([0,-1,-1,1,1],[1,-1,-1,-1,-1]),0);
grams(fromCircs([0,-1,-1,1,1],[1,-1,1,-1,-1]),-10);
grams(fromCircs([0,-1,-1,-1,1,1,1],[1,-1,-1,1,-1,-1,-1]),7);
grams(fromCircs([0,1,1,-1,1,-1,-1],[1,-1,-1,-1,-1,-1,-1]),35);
grams(fromCircs([0,1,1,-1,1,-1,-1],[1,1,-1,1,-1,-1,-1]),-35);
const a=fromSigns("+++----+-----------+-",7);
const v="-+++++++--++-++-+--++++--++-++-+--++-++-+-+++-+--";
const T=Array.from({length:7},(_,i)=>[...v.slice(7*i,7*i+7)].map(c=>c==="+"?1:-1));
grams(make(a,T,a),-1);
const target=[[7,[[-10,-10,121],[0,0,183]]],[54,[[-35,-35,3375],[-1,-1,5985],[7,7,6177],[35,35,6655]]]];
const result=[allowed(5),allowed(7)];if(JSON.stringify(result)!==JSON.stringify(target))throw Error("profiles");

```
