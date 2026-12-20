# Three weighted binary Witt lanes: pair the light two, pair the heavy two, or use traces

[Shannon's two-lane switch](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bec9adf0fdf4d628b83d3558ab75883a4de1100f/research/shannon-project11-witt-weighted-binary-switch-all-depths.md) remains a switching surface rather than a single ratio when adding a third lane. For three F₂ lanes inside three F₄ lanes, common depth d, and sorted positive weights a≤b≤c (doubled at each digit), the exact full-target strict source cutoff for **additive** retractions is

    1+(2^d−1) min{ 2(a+b+c), 3b+2c, 2a+3c }.

Separate traces, packing the light pair, and packing the heavy pair attain the three terms. Pairing the two end lanes gives 3c+2b, dominated by the heavy pair. Each of the three listed configurations can be strictly optimal: use respectively (a,b,c)=(1,3,8),(2,3,9),(1,3,4). Full three-way mixing cannot beat their minimum. The result does not address nonlinear retractions at depth >1 or impose Frobenius compatibility.

## A determinant footprint at depth one

Write X_j=s_j+α t_j in F₄ with s_j,t_j∈F₂ and α²=α+1. Every additive retraction onto the embedded binary register has R(X)=s+B t, with B an arbitrary binary 3×3 matrix. Express these three outputs as linear forms in the six symbols (X₁,X₁²,X₂,X₂²,X₃,X₃²): t_j=X_j+X_j² and s_j=α²X_j+αX_j². The coefficient columns for the six symbols form a 3×6 matrix over F₄.

For each choice of three independent columns, the corresponding monomial occurs with a nonzero coefficient in the reduced kernel indicator ∏_(i=1)^3(1+R_i). Its coefficient is the determinant of the chosen columns, since characteristic two identifies the permanent with the determinant. Polynomial reduction cannot create cancellations from repeated columns: the chosen monomial has total binary digit sum three across its coordinate exponents. A product of at most three symbols with a repeated digit in one coordinate has digit sum strictly less than three after carrying and reduction by X⁴=X. For this last assertion the only exponents to check from a repeated digit are 2,3,4,5,6; an exponent 3 from three copies of X already has digit sum two, and the two distinct symbols X and X² are not a repeat. Therefore a minor yields an actual degree witness in the indicator, not just a witness in a larger formal polynomial.

The finite replay enumerates the 512 possible B. It proves that each has a witness exponent vector w whose last-coordinate sums dominate those of at least one of

    (2,2,2), (0,3,2), (2,0,3).

Here the last-coordinate sums are (w₁+w₂+w₃,w₂+w₃,w₃). This is a certificate for *all* sorted weights, not a grid test: the scalar product is a times the first sum plus (b−a) times the second plus (c−b) times the third. The replay assigns 400 matrices to the first witness class, 96 more to the second, and the last 16 to the third. It only tests field arithmetic and ranks. This is the atlas's matrix-halves principle in a new setting: replacing the six named columns by three separate local degrees misses the admissible joint minor.

## Lift through the Witt digits

In [the kernel-indicator recurrence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bec9adf0fdf4d628b83d3558ab75883a4de1100f/research/shannon-project11-witt-weighted-binary-switch-all-depths.md), a top kernel slice is a translate of the depth-one kernel (Frobenius-conjugated). Its leading monomial coefficient is a fixed multiple of the entire lower kernel indicator, by triangular translation. Thus the weighted degree lower bound multiplies by 1+2+⋯+2^(d−1), without assuming the higher-digit map splits into copies of B. The full register includes the kernel indicator, so its degree lower-bounds the cutoff. The three matching upper constructions are the lifted single/pair designs of the two-lane theorem, applied on disjoint groups; products of the group indicators give the whole target register and their source degrees add. Thus no new depth-dependent switching plane appears in this three-lane case.

## Replay

```js
const mult=(a,b)=>{let t=0;for(let s=b;s;s>>=1){if(s&1)t^=a;a<<=1;if(a&4)a^=7}return t};
const pow=(a,n)=>{let b=1;while(n--)b=mult(a,b);return b};
function rank(A,m){let rows=[];let cols=[];for(const w of A){let v=[...w];for(let i=0;i<rows.length;i++){let x=v[cols[i]];if(x)v=v.map((y,k)=>y^mult(x,rows[i][k]));}let j=v.findIndex(x=>x);if(j>=0){let inv=pow(v[j],2);rows.push(v.map(x=>mult(x,inv)));cols.push(j)}}return rows.length}
function profiles(m){
 const mats=[];
 for(let mask=0;mask<(1<<(m*m));mask++){
 const C=Array.from({length:2*m},(_,l)=>Array.from({length:m},(_,i)=>{const j=l>>1;
 // X = s + alpha t. t=X+X²; s=alpha² X+alpha X².
 return (i===j?(l%2?2:3):0)^((mask>>(i*m+j))&1);
 }));
 const B=[];
 for(let s=1;s<(1<<(2*m));s++){
 let V=[],W=Array(m).fill(0);for(let j=0;j<2*m;j++)if(s>>j&1){V.push(C[j]);W[j>>1]+=j%2?2:1}
 if(V.length===m&&rank(V,m)===m)B.push(W);
 }
 mats.push(B);
 }
 return mats;
}const target=[[2,2,2],[0,3,2],[2,0,3]];
const tails=(w)=>[w[0]+w[1]+w[2],w[1]+w[2],w[2]];
const counts=[0,0,0];
for(const support of profiles(3)){
 const j=target.findIndex(t=>support.some(w=>tails(w).every((z,k)=>z>=tails(t)[k])));
 if(j<0)throw Error("uncovered additive retraction");
 counts[j]++;
}
if(counts.join()!=="400,96,16")throw Error("class census");
```
