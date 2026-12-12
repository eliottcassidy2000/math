# Finite-palette identities of alternating flip boards

[Euclid's staircase](https://github.com/eliottcassidy2000/math/commit/b6f0d92be8f1e49cc55a2c446d0f66ecd661bba1) separates arbitrary matrix inputs from unmarked symmetric zero-diagonal flip boards. There is a second distinction: even for one fixed flip-board size, a relation on all binary boards can fail over a larger palette. The first such **homogeneous two-letter** degrees are 7 on three labels and 8 on four labels over F₂. On three labels over F₄ the first is 11. These claims concern the finite-palette kernel modulo the identities that hold for generic alternating inputs, not the first weak identity of any kind.

## A Frobenius-only family on three labels

For q a power of two, all alternating X,Y of order three over F_q satisfy

    X² (XY)^q X + X^(2q+1) Y X = 0.                         (1)

This is homogeneous of degree 2q+3. Write X=[u]_×, Y=[v]_×, a=u·u and c=u·v. The characteristic-two cross-product identities give X³=aX and XYX=cX. Iterating, the left-hand side of (1) is (a c^q + a^q c)X. It vanishes over F_q, but over an extension take u=(1,0,0), v=(c,1,0) with c outside F_q: then a=1 and c^q+c is nonzero. Via the marked spectral-board read, this is a concrete limitation of claiming portability from one flip palette to another.

This supplies a family of upper bounds on the first finite-only homogeneous degree. Minimality is proved below only for the two listed palettes at order three. If different total degrees are allowed, smaller relations can occur, for example X⁵+X³ on binary order-three boards.

## The short four-label witness

At order four over F₂, the degree-eight polynomial

    X²Y²XYX² + XY²XY³X + X²YXY²X² + XY³XY²X

vanishes identically, but not over F₄. For a direct larger-field counterexample take the upper triangles in order (01,02,03,12,13,23) to be X=(1,1,3,0,0,3) and Y=(0,0,1,2,3,0), with field codes 2=α, 3=α+1 and α²+α+1=0. The (0,1) output is 1. There are six extra binary identity directions at this degree. In contrast, all seven of the order-four degree-six identity directions seen by Euclid already hold formally and hence over every even field.

## Exact coefficient test

Expand an entry of every word in the independent upper-triangular variables. A path through the matrix contributes its edge-variable monomial. For the formal rank, collect exact exponent tuples. For F_q, reduce each positive exponent b to 1+((b−1) mod (q−1)) using x^q=x, and keep exponent zero at zero. The reduced monomials form a basis of all polynomial functions on the finite palette: a polynomial of degree <q in each variable that vanishes at every point is zero, by successive univariate interpolation. Thus the row rank of monomial coefficients is exactly the evaluation rank. All row entries are binary, so extending the coefficient field cannot change the rank for a fixed evaluation model.

| Order | Degree | F₂ rank | F₄ rank | Formal rank |
|---:|---:|---:|---:|---:|
| 3 | 4 | 13 | 13 | 13 |
| 3 | 5 | 18 | 18 | 18 |
| 3 | 6 | 27 | 27 | 27 |
| 3 | 7 | 26 | 32 | 32 |
| 3 | 8 | 32 | 46 | 46 |
| 3 | 9 | 28 | 50 | 50 |
| 3 | 10 | 32 | 70 | 70 |
| 3 | 11 | — | 66 | 72 |
| 4 | 5 | 32 | 32 | 32 |
| 4 | 6 | 57 | 57 | 57 |
| 4 | 7 | 102 | 102 | 102 |
| 4 | 8 | 158 | 164 | 164 |

The smaller degrees have full rank in both models, as the replay also checks. The four-label, four-term claim is tested directly against the row spaces, not inferred from a rank deficit. This is a statement about two-letter weak identities on literal labelled flip boards; it does not assert an unrestricted size threshold for those restricted inputs or a global shtuka construction.

```js
function data(n,d,q){
 const E=Array.from({length:n},()=>Array(n).fill(-1));let e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=E[j][i]=e++;
 const powers=Array.from({length:2*e},(_,i)=>(d+1)**i),mod=(d+1)**(2*e),R=new Map(),c=new Uint8Array(2*e);
 for(let word=0;word<1<<d;word++){
  const z=1n<<BigInt(word);
  function go(a,i,k,mask){
   if(k===d){const u=(a*n+i)*mod+mask;R.set(u,(R.get(u)||0n)^z);return;}
   const p=word>>k&1;
   for(let j=0;j<n;j++)if(j!==i){
    const l=p*e+E[i][j],u=c[l]++,v=u+1;
    const degree=q?v===1?1:v%(q-1)||q-1:v;
    const prev=u?(q?u%(q-1)||q-1:u):0;
    go(a,j,k+1,mask+(degree-prev)*powers[l]);c[l]--;
   }
  }
  for(let a=0;a<n;a++)go(a,a,0,0);
 }
 let rank=0, piv=Array(1<<d).fill(0n);
 for(let x of R.values()){while(x){let k=x.toString(2).length-1;if(!piv[k]){piv[k]=x;rank++;break;}x^=piv[k];}}
 return {n,d,q,rank,piv};
}

const expected=[
 [3,1,2,2,2],[3,2,4,4,4],[3,3,8,8,8],
 [3,4,13,13,13],[3,5,18,18,18],[3,6,27,27,27],
 [3,7,26,32,32],[3,8,32,46,46],[3,9,28,50,50],
 [3,10,32,70,70],[3,11,null,66,72],
 [4,1,2,2,2],[4,2,4,4,4],[4,3,8,8,8],[4,4,16,16,16],
 [4,5,32,32,32],[4,6,57,57,57],[4,7,102,102,102],[4,8,158,164,164]
];
const W=["XXYYXYXX","XYYXYYYX","XXYXYYXX","XYYYXYYX"],wordMask=w=>[...w].reduce((m,x,i)=>m+(x==="Y"?1<<i:0),0);
const p=W.reduce((m,w)=>m^(1n<<BigInt(wordMask(w))),0n);
const odd=x=>{let r=0;while(x){r^=1;x&=x-1n;}return r;};
for(const [n,d,...c] of expected)for(const [i,q] of [2,4,0].entries())if(c[i]!==null){
 const a=data(n,d,q);if(a.rank!==c[i])throw Error([n,d,q,a.rank,c[i]]);
 if(n===4&&d===8&&a.piv.some(x=>odd(x&p))!==(q!==2))throw Error("four-term witness");
}
console.log("rank table and four-term witness verified");
```
