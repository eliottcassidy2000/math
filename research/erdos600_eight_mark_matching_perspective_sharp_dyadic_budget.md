# Eight marked routes: perfect matching views restore rank, with two extra dyadic digits

[Shannon's eight-route cut rank obstruction](https://github.com/eliottcassidy2000/math/blob/10ed6a4a04dee04c98b05613584ef5c8174de75a/research/erdos600_petersen_outer_pentad_integral_readout.md) cannot be repaired by increasing precision alone. A concrete additional perspective works: read the total weights of balanced splits crossing all four edges of each perfect matching on the eight labels. This is an exact finite readout of a histogram on 35 unordered splits of type 4|4. It does not recover placements or decide a voltage-trap problem.

There are 28 pair-cut rows and 105 matching rows. The exact invariants are:
```
bank             rational rank      nonzero dyadic Smith factors
pair cuts             21             1^6, 2^14, 4
matching only         35             1^14, 2^14, 4^6, 8
joined                35             1^14, 2^20, 4
```
The full-rank banks have no odd Smith factors. Thus the joined bank recovers all 35 coordinate parities of an arbitrary signed integer histogram modulo **8**, and not modulo 4. Matching alone needs **16**. Both lower bounds already hold for actual binary weights: compare the zero histogram and the all-ones histogram. Every cut row contains exactly binom(6,3)=20 splits, every matching row exactly 2³=8 splits. The matching row is an eight-label extension of the affine plane rows on six labels. [Euler's order-threshold proof](https://github.com/eliottcassidy2000/each-problem/commit/6621a0109dde08dffdca1e1d0d267b5be0b89363) says quartic-order views already suffice over the rationals; the statement here supplies an explicit symmetric matching bank and its sharp integer precision.

## Verification and the odd-prime check

Choose one half containing label 0 as representative for each split. A cut detects opposite signs in its named pair; a matching detects opposite signs on all its pairs. With U the matching matrix, the (S,T) entry of UᵀU equals a!(4−a)! for a=|S∩T|: a matching crossing both splits must separately match the two pairs of opposite intersection cells. The exact determinant is 192·24²⁰·12¹⁴. Thus only 2 and 3 can divide a matching Smith factor. Direct reduction mod 3 gives full column rank, eliminating 3. The joint bank contains every matching row, so also has no odd Smith factor.

The following independent replay uses a modular diagonalization with pivot of smallest dyadic valuation. All valuations are below the test modulus 16. In particular it checks the result via invertible row and column operations without inferring Smith invariants from the Gram determinant.
```js
const n=8,N=1<<n;
const pop=x=>{let a=0;while(x){x&=x-1;a++;}return a;};
const S=[];for(let x=1;x<N;x+=2)if(pop(x)===4)S.push(x);
const labels=Array.from({length:n},(_,i)=>i), pairs=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
const cross=(x,[i,j])=>((x>>i)^(x>>j))&1;
function match(a){
 if(!a.length)return [[]];
 return a.slice(1).flatMap(v=>match(a.filter(x=>x!==a[0]&&x!==v)).map(rest=>[[a[0],v],...rest]));
}
const C=pairs.map(e=>S.map(x=>cross(x,e)));
const U=match(labels).map(M=>S.map(x=>M.every(e=>cross(x,e))?1:0));
function binarySmith(A){
 const G=A.map(v=>v.slice()), B=16, out=[0,0,0,0];
 const val=x=>x?Math.log2(x&-x):99;
 for(let r=0;r<Math.min(G.length,S.length);r++){
   let d=99,s=r,t=r;
   for(let i=r;i<G.length;i++)for(let j=r;j<S.length;j++)
     if(val(G[i][j])<d){d=val(G[i][j]);s=i;t=j;}
   if(d===99)break;
   [G[r],G[s]]=[G[s],G[r]];
   for(let i=r;i<G.length;i++)[G[i][r],G[i][t]]=[G[i][t],G[i][r]];
   const p=2**d, odd=G[r][r]/p;
   let u=1;while(u*odd%B!==1)u+=2;
   for(let j=r;j<S.length;j++)G[r][j]=G[r][j]*u%B;
   for(let i=r+1;i<G.length;i++){
     const a=G[i][r]/p;
     for(let j=r;j<S.length;j++)G[i][j]=(G[i][j]-a*G[r][j])&(B-1);
   }
   for(let j=r+1;j<S.length;j++){
     // Entries in this column below r are unchanged by the column operation.
     G[r][j]=0;
   }
   out[d]++;
 }
 return out;
}
function rank3(A){
 const G=A.map(v=>v.slice()), L=G.length, N=G[0].length;
 let r=0;
 for(let j=0;j<N;j++){
  let k=r;while(k<L&&!G[k][j])k++;
  if(k===L)continue;
  [G[r],G[k]]=[G[k],G[r]];
  const s=G[r][j]; for(let c=j;c<N;c++)G[r][c]=G[r][c]*s%3;
  for(let i=r+1;i<L;i++){const b=G[i][j];for(let c=j;c<N;c++)G[i][c]=(G[i][c]+9-b*G[r][c])%3;}
  r++;
 }
 return r;
}
const f=[1n,1n,2n,6n,24n];
const G=S.map(s=>S.map(t=>f[pop(s&t)]*f[4-pop(s&t)]));
let q=1n;
for(let k=0;k<S.length-1;k++){
 const b=G[k][k];if(!b)throw Error("Gram pivot");
 for(let i=k+1;i<S.length;i++)for(let j=k+1;j<S.length;j++){
  const u=G[i][j]*b-G[i][k]*G[k][j];
  if(u%q)throw Error("Bareiss division");
  G[i][j]=u/q;
 }
 q=b;
}
if(G.at(-1).at(-1)!==192n*24n**20n*12n**14n||rank3(U)!==35)throw Error("odd primary check");
if(String(binarySmith(C))!=="6,14,1,0"||String(binarySmith(U))!=="14,14,6,1"||
   String(binarySmith(C.concat(U)))!=="14,20,1,0")throw Error("dyadic check");
```
For the cut rank one may also use the 21-dimensional rational result linked above. In the dyadic replay the pivot-row entries after its pivot can be set to zero by subtracting exact multiples of the pivot column, which is already zero below. Since the two full-rank banks have no undetected higher valuations, inversion after the indicated number of digits is well-defined for parity in every original coordinate.
