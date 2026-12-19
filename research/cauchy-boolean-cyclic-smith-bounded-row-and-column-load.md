# Cyclic Smith presentations with both row and column load three

[Hardy's logarithmic binary construction](https://github.com/eliottcassidy2000/math/blob/c857402a7877dce90d128c472a774bef13ff7b3a/research/hardy-boolean-cube-cyclic-smith-logarithmic-construction.md) asks for row load three. [Weil's improvement](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2ba69813f595d951625a7c6591c41b09cf3188de/research/weil-logarithmic-smith-three-term-sharp-row-load.md) achieves that, but one parameter may still occur many times. The following controls **both** loads without signs in the matrix.

For every integer s≥2, put k=floor(log₂s), let w be the number of ones after the leading binary digit, and R the number of runs of ones in the whole word. There is a square 0/1 presentation of Z/s with
```
m ≤ min(3k+2w+1, 3k+2R+3)
```
rows and columns, each of load at most three. Add one marked origin to view it as an affine Boolean bank; the fixed affine 1 is not included in the load. Odd s gives full binary rank and exactly the prescribed cyclic odd torsion.

## Ordinary digits with a bounded-use copy chain

Start with a generator t and current value z=t. For each 1-bit that will be used after the leading digit, create one separate positive copy c_j=t through two links c_(j−1)+n_j=0 and n_j+c_j=0 with c_0=t. No link or copy is needed for a 0-bit. The Horner step for a bit b is
```
a+z=0,
d+z+b c_j=0,
z_new+a+d=0.
```
Use each c_j in one step, and omit its term when b=0. This is a three-entry realization of z_new=2z+b t. All new variables are unit-pivot eliminations; finally impose z_final=0. The presentation leaves precisely s t=0 with no other relations. The copy chain contributes 2w variables and the k steps contribute 3k, plus t itself.

Every intermediate Horner value occurs in its definition and twice in the next step, never more. Each positive copy occurs in its definition, at most once in the next link, and once at its designated bit. Every negative link occurs twice. The root t occurs twice in the first step and at most once in the copy chain; the final value has one defining and one final relation. This proves the column bound as well as the row bound.

## Signed run digits without signed matrix entries

Replace every maximal binary run supported on positions a,…,b by +2^(b+1)−2^a. The nonzero signed digits are distinct and alternate in sign, starting from a leading + at position k+1. There are 2R−1 signed nonzero digits after this leading one. Feed these using only a **single** new copy step c_new+c_old=0 each time a nonzero digit appears: the sign flips automatically and supplies exactly the next required ±t. The same three-entry Horner step uses c_new, so no minus entry ever appears in the matrix itself. There are k+1 Horner steps, 2R−1 copy variables, and one root, giving the stated 3k+2R+3. The same load check applies. This version saves many copies on long runs. Both versions keep the full cyclic Smith form, not merely the determinant. Direct sums give every finite odd abelian group with the same per-row and per-column bounds in the associated cube presentation.

For s>1 odd, load three is sharp on either side: a presentation with rows of load at most two has graph relations x=0 and x+y=0, producing only free components, trivial components or order-two components; transpose gives the same obstruction for column load at most two. For any square 0/1 presentation of a cyclic order-s group with row load ≤3, Hadamard's determinant inequality forces m≥ceil(2 log₃ s). Thus the logarithmic size is order-optimal under this sparsity constraint, without claiming the best constant. In contrast [Shannon's Fibonacci construction](https://github.com/eliottcassidy2000/math/blob/546b8e5017b375b9b2e0bfb43aee4cedd0553250/research/boolean-cube-prescribed-smith-groups-logarithmic-fibonacci-construction.md) optimizes size in a less constrained class.

## Replay

Exact determinants and both load constraints were checked in 510 constructions, two per integer s from 2 through 256. The explicit unit-pivot elimination above proves cyclicity for every s.

```js
function bank(s,mode){
 let rows=[],m=1;const fresh=()=>m++;
 const add=(...a)=>{if(new Set(a).size!==a.length)throw Error("duplicate coordinate");rows.push(a);};
 const bits=s.toString(2),k=bits.length-1,w=bits.slice(1).split("1").length-1;
 let z=0;
 if(mode==="ordinary"){
  let a=0;const copies=[];
  for(let i=0;i<w;i++){const n=fresh(),x=fresh();add(a,n);add(n,x);copies.push(x);a=x;}
  let j=0;for(const b of bits.slice(1)){
   const u=fresh(),v=fresh(),x=fresh();add(z,u);
   if(b==="1")add(z,v,copies[j++]);else add(z,v);
   add(u,v,x);z=x;
  }
 }else{
  const ds=new Map();
  for(let i=0;i<bits.length;){
   if(bits[bits.length-1-i]==="0"){i++;continue;}
   const a=i;while(i<bits.length&&bits[bits.length-1-i]==="1")i++;
   ds.set(a,-1);ds.set(i,1);
  }
  let a=0;const L=bits.length;
  for(let i=L-1;i>=0;i--){
   const u=fresh(),v=fresh(),x=fresh();add(z,u);
   if(ds.has(i)){const b=fresh();add(a,b);a=b;add(z,v,a);}else add(z,v);
   add(u,v,x);z=x;
  }
 }
 add(z);
 if(rows.length!==m)throw Error("nonsquare");
 const A=rows.map(a=>Array.from({length:m},(_,j)=>BigInt(+a.includes(j))));
 if(rows.some(a=>a.length>3)||A[0].some((_,j)=>A.reduce((u,r)=>u+r[j],0n)>3n))throw Error("load");
 return A;
}
function determinant(A){
 const m=A.length;let d=1n,sgn=1n;
 for(let i=0;i<m-1;i++){
   const j=A.findIndex((r,j)=>j>=i&&r[i]!==0n);if(j<0)return 0n;
   if(i!==j){[A[i],A[j]]=[A[j],A[i]];sgn=-sgn;}
   const p=A[i][i];for(let k=i+1;k<m;k++){
    for(let h=i+1;h<m;h++)A[k][h]=(A[k][h]*p-A[k][i]*A[i][h])/d;
    A[k][i]=0n;
   }d=p;
 }
 return sgn*A[m-1][m-1];
}
function replay(){
 for(let s=2;s<=256;s++)for(const mode of ["ordinary","signed"]){
  const d=determinant(bank(s,mode));if(d!==BigInt(s)&&d!==-BigInt(s))throw Error([s,mode,String(d)]);
 }
 return 510;
}
console.log(replay());
```
