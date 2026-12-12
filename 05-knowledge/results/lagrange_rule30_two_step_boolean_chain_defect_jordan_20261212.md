# Rule 30's two-step Boolean chain defect reads the zero runs

[Hardy's one-step rank law](./hardy_rule30_boolean_jacobian_boundary_rank_20261212.md) measures actual single-bit changes. Composing such matrices is tempting, but gives a different comparison. At two steps the discrepancy has a simple exact rank and Jordan form. This is a finite result for every input, not an assertion about the single-seed infinite orbit.

On w≥4 sites, use either a ring or a strip with fixed walls reimposed at each iteration. Let J_G(x) have columns G(x+e_j)+G(x) over F₂, and define
```
C(x) = J_(F²)(x) + J_F(F(x)) J_F(x),
```
where F is one update of Rule 30. Write y_i=1+x_i, so a 1 in y is a zero in the original input.

**Ring.** Except on the all-zero input, rank C is exactly the number of original zeros. A cyclic zero run of length g contributes one size-one Jordan block at eigenvalue 1 and, for g≥2, one block of size g−1 at eigenvalue 1. The rest of C is zero (all zero-eigenvalue blocks have size one). The all-zero input gives C=I+cyclic shift of rank w−1.

**Strip.** With ports 1,…,w and fixed right wall b, rank C is the number of zeros in x_2,…,x_w, plus 1 if x_(w−1)=0, x_w=1, and b=0. The left wall does not affect this rank.

## Exact column formula

The local update is F_i(x)=x_(i−1)+x_i+x_(i+1)+x_i x_(i+1). Change its input by a vector d. After subtracting the sum of its individual responses, the only term remaining at site i is d_i d_(i+1). For a change of original bit j, the intermediate changes at j−1,j,j+1 are respectively y_(j−1),y_(j+1),1 (subject to walls). Only the adjacent pairs (j−1,j) and (j,j+1) can give a quadratic term; on a ring of length at least four the two ends of this triple are not neighbors. This gives the two possible entries in column j,
```
C_(j−1,j) = y_(j−1) y_(j+1),
C_(j,j) = y_(j+1).
```
Drop an out-of-range row on a strip, and drop C_(w,w) as well because the second step's right wall is never changed. The off-diagonal entry in column w uses y_(w+1)=1+b.

On a ring, let P be the diagonal-pivot indices (i with y_(i+1)=1). All nonzero columns are in P: an off-diagonal term at (i,i+1) requires y_(i+2)=1. If the input is not all-zero, a cyclic cut at a missing pivot shows C_PP is invertible, with diagonal ones and only consecutive upper-diagonal entries. Reordering to put P first gives a matrix of the form [[A,0],[B,0]], which is similar to A⊕0 since A is invertible. A zero run of length g starting at b gives pivots at b−1,…,b+g−2. The off-diagonal entries link pivots b,…,b+g−2, and leave the first pivot b−1 unlinked; hence the stated Jordan list. If all bits are zero, substitution gives I+cyclic shift and its kernel is the constant vectors.

On the strip, every diagonal pivot gives an independent row by triangularity. A row with no pivot and an off-diagonal entry is the lone unit in column i+1. For i≤w−2, the next row already equals that unit: its diagonal is present, and its next entry vanishes because y_(i+1)=0. Only i=w−1 can add a new row, exactly in the boundary case stated. Row w is zero.

For independent fair input on a ring, the discrepancy typically has rank about w/2 (it is a binomial zero count except for one word). The simple chain rule holds on only the all-one word. This is a concrete distinction between a polynomial chain rule before imposing x_i²=x_i and a comparison built from actual Boolean bit flips. The rank of the defect is not the rank of either of the two matrices being compared.

## Replay

40,880 direct boards including all four wall choices and the ring through width 12. A further 90,008 ranks of powers of C+I check the Jordan blocks.

```js
function rank(v){
 const piv=[];let n=0;
 for(let z of v){while(z){let j=31-Math.clz32(z);if(piv[j])z^=piv[j];else{piv[j]=z;n++;break;}}}return n;
}
function mv(A,v){let u=0;while(v){const z=v&-v;v^=z;u^=A[31-Math.clz32(z)];}return u;}
const check=x=>{if(!x)throw Error("failed");};
let forms=0,jordan=0;
for(let w=4;w<=12;w++){
 const mask=(1<<w)-1;
 for(let bx=0;bx<5;bx++){
 const ring=bx===4, left=bx&1,right=bx>>1&1;
 function F(x){
 let L=(x<<1)&mask,R=x>>1;
 if(ring){L|=x>>(w-1);R|=(x&1)<<(w-1);}
 else{L|=left;R|=right<<(w-1);}
 return L^(x|R);
 }
 for(let x=0;x<=mask;x++){
 const y=F(x),z=F(y),C=[],J=Array.from({length:w},(_,j)=>F(y^(1<<j))^z);
 const b=i=>ring?x>>((i+w)%w)&1:i===w?right:i<0?left:x>>i&1;
 for(let j=0;j<w;j++){
  const r=F(x^(1<<j)), literal=F(r)^z^mv(J,r^y);
  let predicted=0;
  if((ring||j<w-1)&&!b(j+1))predicted^=1<<j;
  if((ring||j>0)&&!b(j-1)&&!b(j+1))predicted^=1<<((j-1+w)%w);
  check(literal===predicted);C.push(literal);
 }
 let zeros=0;for(let i=+!ring;i<w;i++)zeros+=1-b(i);
 const want=ring?zeros- +(x===0):zeros+ +(!b(w-2)&&b(w-1)&&!right);
 check(rank(C)===want);forms++;
 if(ring&&x){
  const sizes=[];
  for(let i=0;i<w;i++)if(b(i-1)&&!b(i)){
   let g=0;while(!b(i+g))g++;sizes.push(1);if(g>1)sizes.push(g-1);
  }
  const U=C.map((c,j)=>c^(1<<j));
  let P=U;
  for(let t=1;t<=w;t++){
   check(rank(P)===w-zeros+sizes.reduce((s,g)=>s+Math.max(0,g-t),0));
   P=P.map(v=>mv(U,v));jordan++;
  }
 }
 }
 }
}
console.log({forms,jordan});
```
