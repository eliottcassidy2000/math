# The complete binary fibers of the labeled uniform spectral atlas

Register the columns of a binary n×n matrix M by each labeled permutation P and read the characteristic polynomial of MP via the [tied tournament Pfaffian](https://github.com/eliottcassidy2000/math/commit/5f6f99932d484d6329027a9b97b209074e57a5b4). What can even the full labeled atlas forget? The following gives **all** binary fibers, extending the [constant-transcript families](https://github.com/eliottcassidy2000/math/commit/b70620788017cc9e98b1bcc92a3a1dda4bc1f618):

1. **Both row and column sums vary.** The fiber is a singleton except for the paired block switch below. That switch gives exactly two boards, never more.
2. **Exactly one set of sums is constant, and the matrix is not additive.** If row sums are constant, only the positions of constant columns can be interchanged: when c such columns contain k full ones, the fiber has binom(c,k) members. Dually, for constant column sums interchange only constant rows.
3. **Both sets of sums are constant.** The fiber is a singleton.
4. **Additive board.** Exactly the recorded family of k full rows or k full columns, with fiber size 2 binom(n,k) for 0<k<n. The constant boards at k=0,n are singletons.

In case 1, let A be the low-row-sum group and B the low-column-sum group. A twin exists exactly when there are two levels for each set of sums, |A|+|B|=n, the A×B block is all zero and A^c×B^c is all one. The twin replaces these opposite constant blocks by ones and zeros respectively. The two cross blocks are necessarily square and regular, and they do not change. This is a literal binary matrix equivalence, not a statement about forgetting vertex markings or about an absolute shtuka. The [registered seam atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/aa953b5b8806f65aae93f85779a67f59b20ef257) distinguishes this column registration from simultaneous relabeling.

## Real information retained by the atlas

In the orthogonal decomposition of the coordinate space into the constant line and its orthogonal complement, write M=(a,b;c,D) and P=1⊕Q. The characteristic polynomial is
```
(λ−a) det(λI−DQ) − b Q adj(λI−DQ)c.
```
The trace atlas determines a and D: the differences of permutation matrices from transposing two assignments contain every outer product (e_i−e_j)(e_k−e_l)^T, hence span the zero-row/zero-column block. The average permutation is identity on the constant line and zero on the other block. After subtracting the first term in the formula, the leading remaining coefficient is −bQc. The same spanning argument recovers cb. Conversely the displayed formula depends only on a,D,cb, so this record determines all higher coefficients. This is the constant-direction rank-one reduction raised by Ramanujan and independently derived by Cauchy in the spectral thread. Over the reals the only nondegenerate ambiguity is reciprocal scaling of b and c.

## Impose the binary alphabet

For any two boards M,N in one fiber, equality of (a,D) says their difference is row-plus-column additive with total sum zero. If both directions of the difference vary, the integer entry range is contained in {−1,0,1} and each nonconstant coordinate contributes at least one to its range. Therefore both have exactly two levels one unit apart. Writing N−M = 1_A(i)+1_B(j)−1 forces |A|+|B|=n, and M has zero and one on the two constant blocks described above.

If both centered row and column sums of M are nonzero, equality of the rank-one record means the centered row sums of N are s times those of M and the centered column sums are 1/s times those of M. For a nontrivial twin neither difference direction is constant. Thus each cross block is regular, since row and column sums are constant within each group and the other block on that group is already constant. Put r=|A|, h=|B|=n−r, and let the cross-square degrees be e on the r-square and f on the h-square. The row difference between groups in M is R=e−f−r, and the column difference is C=f−e−h. After the block switch they become R+n=−C and C+n=−R. Both R and C are nonpositive by 0≤e≤r and 0≤f≤h, and are strictly negative in the nondegenerate case. Hence A,B are forced by the low levels and the rank-one product is unchanged. This proves that the switch works and is unique.

If only the row sums are constant and both boards are row-regular, their difference can depend only on columns. A column can be changed by a nonzero constant only when it is entirely zero or one; preserving total sum fixes the number of ones among the constant columns. If the second board is instead column-regular, and the first is not, a varying difference in both directions would force e=r,f=0 by the same block geometry (R=0). But these extreme cross blocks make the first board entirely column-constant, hence additive. A difference varying in only one direction cannot create a different doubly regular board from a row-regular nonadditive board: changing constant columns cannot make their sums equal to any nonconstant column's sum, and if there are no constant columns it makes no change. The column-regular case is symmetric. For a doubly regular board the same constant-column/row test allows no change except that completely constant matrices are already singletons. Additive binary boards have at most one varying axis (two varying axes give entry range at least two), so their fibers reduce to the full-row/full-column case.

## Census and exact size formula

Let R_m be the total number of regular labeled m×m binary matrices, summing over their common row/column degree. The number of nondegenerate two-board fibers is
```
1/2 · sum_(r=1)^(n−1) binom(n,r)^2 · (R_r R_(n−r) − 2).
```
Choose the two low sets and the two regular cross squares. Their two extreme combinations make one of the centered directions vanish; exclude those, then divide by two for the involution. The largest possible fibers are the full-row/full-column ones from item 4.

An exact scan compares the predicted fiber sizes against the first two trace statistics on **every** labeled registration for each of the 2^(n²) boards, n=2,3,4. At n=4 there are 64,675 fibers: 63,836 singletons, 668 nondegenerate twins, 168 nonadditive constant-column/row fibers of size >1, and three nontrivial additive fibers.

```js
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(v=>[x,...v])):[[]];
const bin=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return Math.round(a);};
const tc=[];
for(let n=2;n<=4;n++){
 const P=perms(Array.from({length:n},(_,i)=>i)),F=new Map(),n2=n*n;
 for(let m=0;m<2**n2;m++){
  const at=(i,j)=>(m>>>(i*n+j))&1;
  const rs=Array(n).fill(0),cs=Array(n).fill(0);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){rs[i]+=at(i,j);cs[j]+=at(i,j);}
  const R=Math.min(...rs),C=Math.min(...cs),rn=new Set(rs).size,cn=new Set(cs).size;
  const add=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>at(i,j)-at(i,0)-at(0,j)+at(0,0))).flat().every(x=>x===0);
  let want=1,type="singleton";
  if(add){const k=rs.reduce((a,b)=>a+b,0)/n;if(k>0&&k<n){want=2*bin(n,k);type="additive";}}
  else if(rn===1||cn===1){
   const s=rn===1?cs:rs,a=s.filter(x=>x===n).length,b=s.filter(x=>x===0).length;want=bin(a+b,a);if(want>1)type="degenerate";
  }else if(rn===2&&cn===2){
   const A=rs.filter(x=>x===R).length,B=cs.filter(x=>x===C).length;
   if(A+B===n&&rs.every((x,i)=>cs.every((y,j)=>x===R&&y===C?!at(i,j):x!==R&&y!==C?at(i,j):true))){want=2;type="twin";}
  }
  let sig="";
  for(const p of P){let t=0,s=0;for(let i=0;i<n;i++){t+=at(i,p[i]);for(let j=0;j<n;j++)s+=at(i,p[j])*at(j,p[i]);}sig+=t+","+s+";";}
  if(!F.has(sig))F.set(sig,[0,want,type]);const a=F.get(sig);a[0]++;if(a[1]!==want||a[2]!==type)throw Error("type "+m);
 }
 const H={};for(const [size,want,type] of F.values()){if(size!==want)throw Error("size "+n);H[type]=(H[type]??0)+1;}
 tc.push([n,F.size,H]);
}
if(JSON.stringify(tc)!=="[[2,9,{\"singleton\":4,\"twin\":4,\"additive\":1}],[3,448,{\"singleton\":392,\"twin\":54,\"additive\":2}],[4,64675,{\"singleton\":63836,\"twin\":668,\"additive\":3,\"degenerate\":168}]]")throw Error("census");
```
