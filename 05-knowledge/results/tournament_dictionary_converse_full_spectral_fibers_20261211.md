# Keeping both spectra collapses a converse attachment cube to one global sign

**PROVED.** For the [marked converse involution](tournament_dictionary_converse_symmetric_observer_fibers_20261211.md), let JAJ=−A, and use only physical observers Jw=w. For a binary attachment v, write v=x+y on the J-positive and J-negative sheets. As w ranges over these signs, the **two full characteristic polynomials** for each flipped observer arc determine exactly **(y, {x,−x})**. Equivalently their only possible ambiguity is v↔−Jv. In order n=2m+ε, this gives (2^n+(1−ε)2^m)/2 records, versus 3^m if one keeps only differences.

Once y is known, the quadratic read below uses at most k+1 additional observers chosen adaptively, where k is the number of nonzero orbit coordinates of x. If k is 0 or 1, no additional observers are needed. One named bit on the support of x decides the final sign, if present. A bit at an unequal pair need not help. This is a theorem for the whole symmetric bank with a finite upper budget, not a single-observer theorem.

## The coefficient discarded by the difference

Let D(z)=det(zI−A), R=(zI−A)^−1 and R_e=(R+Rᵀ)/2, R_o=(R−Rᵀ)/2. From the two extended adjacency matrices B_± take the average of their characteristic polynomials, divided by D(z). Schur complementation gives

    (z+vᵀR_e v)(z+wᵀR_e w) − (wᵀR_e v)² + (wᵀR_o v)² + 1.

The two individual formulas differ only through the cross term with the arc sign in the last square. Because R_e preserves each sheet and R_o interchanges them, wᵀR_e v uses only x; wᵀR_o v uses only y. Both individual spectra are therefore unchanged under x→−x. The differences determine y by the one-sheet theorem.

The coefficient of z⁻² in the displayed average, after subtracting the known wᵀA²w and n², is

    L_w = vᵀA²v − (wᵀv)² = vᵀA²v − (wᵀx)².

Indeed R_e=z⁻¹I+z⁻³A²+… and R_o=O(z⁻²); the latter square does not contribute at this order. On the cube of independent sign choices for the vertex orbits, the cross coefficients of L_w give every pair product of the orbit coordinates of x, up to their known nonzero scale factors. Their individual magnitudes are known from y, since in a transposed pair either its sum or its difference is zero, and a fixed entry always has magnitude one. These data specify x up to its common sign. Fixed points of v↦−Jv are exactly the 2^m all-opposite-pair attachments when ε=0, and there are none when ε=1. Orbit counting gives the formula.

## A small adaptive bank

Choose any base symmetric observer w, and write a_i for the contribution to wᵀx from active orbit i, with known nonzero |a_i|. Let S=Σa_i. For w_i obtained by flipping orbit i, the measured increment is

    L_(w_i) − L_w = 4a_i(S−a_i).

For one named active orbit r, the measurement pair w,w_r detects whether S=0: add 4a_r² to this increment. If S≠0, use all remaining flips from w. Each corrected increment then gives a_iS, hence all relative signs. If S=0 use w_r as the base instead, where the new sum is −2a_r≠0; the old w is already its r-th flip. Again there are k+1 total observers. They all have legal sign columns on actual tournament extensions.

**Dictionary.** Differencing gives a cube of independent hidden equal-pair signs; averaging retains a rank-one quadratic projector on those signs. The deck involution then identifies just antipodes on the positive sheet, with the negative sheet untouched. This is literal labeled spectral algebra, not an unmarked metagraph invariant or a statement that Rule 30 visits both branches.

## Exact replay (Node.js)

```js
const dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
const mm=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0)));
const tr=a=>a.reduce((s,r,i)=>s+r[i],0);
const c24=a=>{const b=mm(a,a),s=tr(b);return [-s/2,(s*s-2*tr(mm(b,b)))/8];};
let evals=0;
for(let n=2;n<=7;n++)for(const style of [0,1]){
 const m=n>>1,k=m+n%2,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i)));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(style){
  const a=n-1-j,b=n-1-i;if(i*n+j>a*n+b)continue;
  const z=((i*i+j*j+i*j+3*i+7*j+1)%11)<5?-1:1;
  A[i][j]=A[a][b]=z;A[j][i]=A[b][a]=-z;
 }
 const [a2,a4]=c24(A), A2=mm(A,A);
 const wmask=b=>Array.from({length:n},(_,i)=>b>>Math.min(i,n-1-i)&1?1:-1);
 const G=new Map(),H=new Map();
 for(let b=0;b<2**n;b++){
  const v=Array.from({length:n},(_,i)=>b>>i&1?1:-1);
  const y=Array.from({length:m},(_,i)=>v[i]-v[n-1-i]);
  const x=Array.from({length:k},(_,i)=>i===n-1-i?v[i]:v[i]+v[n-1-i]);
  const full=[y.join(",")];
  for(let t=0;t<2**k;t++){
   const w=wmask(t);
   const pair=[1,-1].map(s=>c24([...A.map((row,i)=>[...row,v[i],w[i]]),[...v.map(x=>-x),0,s],[...w.map(x=>-x),-s,0]]));
   const [b2,b4]=pair[0].map((v,k)=>(v+pair[1][k])/2);
   const L=b4-a2*b2+a2*a2-a4-dot(w,A2.map(r=>dot(r,w)))-n*n;
   const want=dot(v,A2.map(r=>dot(r,v)))-dot(w,v)**2;
   if(L!==want)throw Error([n,b,t,L,want]);
   full.push(L);evals++;
  }
  const i=x.findIndex(v=>v!==0),canon=x.map(v=>i>=0&&x[i]<0?-v:v);
  const target=[...y,";",...canon].join(","),record=full.join(";");
  if((G.has(record)&&G.get(record)!==target)||(H.has(target)&&H.get(target)!==record))throw Error("full fiber");
  G.set(record,target);H.set(target,record);
 }
}
console.log({evals});
```

5,840 exact coefficient comparisons in orders 2–7, also checking the complete record partition supplied by the differences and the quadratic coefficient.
