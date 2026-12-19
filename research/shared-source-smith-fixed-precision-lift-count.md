# Fixed higher-digit Smith frames: an exact lift count

Extend the [fixed-residue test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4680fd7ec6f09098325f59d2d4266d5d71f83bb3/research/heraclitus-shared-source-smith-fixed-residue-frames.md) from a single digit to any specified number k≥1. This is ordinary DVR linear algebra, not a Frobenius or measured-geometry gluing theorem.

Let O be a DVR with uniformizer π and finite residue field of size q. Target the lattice D with axes π^(c_i), and prescribe each source frame U_h mod π^k in GL_n(O/π^k). Concatenate source columns with exponent labels a_j. Containment requires U_ij divisible by π^(c_i−a_j) when c_i>a_j. This is compatible with the frame precisely when its first min(k,c_i−a_j) known digits are zero in those entries.

For contained lifts, normalize Q_ij=π^(a_j−c_i)U_ij. In the residue of Q, row i has independently free coordinates exactly in columns with a_j≤c_i−k; every other coordinate is determined. More explicitly, an entry is zero if a_j>c_i, is read from the known divided frame if 0≤c_i−a_j<k, and is free otherwise. There is no additional invertibility constraint on these free digits: the original frames are invertible already mod π.

Order rows by nondecreasing target exponent and let F_i be the coordinate subspace on the free columns of row i, with dimension d_i. Regard the fixed part of that row as b_i (free positions filled by zero). Let r_i be the rank of the previous rows b_1,…,b_(i−1) after projection mod F_i. Let ε_i be 1 if the projected b_i belongs to their span, else 0. Then the number of normalized residue completions with full row rank is the product, over i=1,…,n, of
```
q^d_i − ε_i q^(i−1−r_i).
```
Stop with count zero at the first zero factor. Dividing by q^(sum d_i) gives the exact fraction of contained lifts that fill the target, for uniform independent free digits. It also gives the proportion at any common finite precision that sees all those digits (precision at least max(k,1+max(c_i−a_j)) suffices).

## Proof

The sum fills the target exactly when the normalized residue spans, by Nakayama. For any previously chosen independent rows, F_j⊆F_i for j<i, so their span W has an entirely prescribed image of rank r_i in the quotient by F_i. If b_i does not project to that image, no choice of its free digits is dependent. Otherwise (b_i+F_i)∩W is a translate of F_i∩W, of dimension i−1−r_i. Thus the number of bad choices is the stated power of q independently of the actual preceding choices. Multiply these uniform counts. This proof handles ties in the target exponents and arbitrary fixed digits; it does not move any prescribed frames.

At k=1 a block with s rows of level t and same-level prescribed rank e needs s−e new independent vectors in lower columns. Previous rows have zero projection to the complement of those lower columns, so the formula recovers the fixed-residue criterion.

## First strict difference between the first and second digits

Take two copies of source list (0,2), target (0,1), and both source frames equal to I mod π. The only relevant normalized residue columns are (1,x),(1,y); they span exactly for x≠y. At one-digit precision the success fraction is 1−1/q. At two digits prescribe frames [[1,0],[πx,1]] and [[1,0],[πy,1]] mod π². Those are compatible with the containment in every case but now fully determine whether the target is filled. Thus equal Smith lists and equal residue frames can still need a higher-digit alignment; the projected-prefix ranks identify exactly where that information is used.

### Replay

The following checks 5,307 finite flag-affine completion tables over F₂ and F₃ against exhaustive assignment of their free digits.
```js

function rank(M,q){
 if(!M.length)return 0;
 M=M.map(r=>r.slice());let h=0;
 for(let j=0;j<M[0].length&&h<M.length;j++){
  let i=h;while(i<M.length&&!M[i][j])i++;if(i===M.length)continue;
  [M[i],M[h]]=[M[h],M[i]];const a=M[h][j];
  for(let k=h+1;k<M.length;k++){const b=M[k][j];for(let l=j;l<M[k].length;l++)M[k][l]=((a*M[k][l]-b*M[h][l])%q+q)%q;}h++;
 }return h;
}
function predict(B,d,q){
 let w=0,ans=1;
 for(let i=0;i<B.length;i++){
  const P=B.slice(0,i+1).map(r=>r.slice(d[i])),r0=rank(P.slice(0,-1),q),r1=rank(P,q);
  ans*=q**d[i]-(r0===r1?q**(i-r0):0);if(!ans)return 0;w+=d[i];
 }return ans;
}
function brute(B,d,q){
 let A=B.map(r=>r.slice()),V=d.flatMap((z,i)=>Array.from({length:z},(_,j)=>[i,j])),res=0;
 function rec(v){if(v===V.length){res+=+(rank(A,q)===B.length);return}
 let [i,j]=V[v];for(let x=0;x<q;x++){A[i][j]=x;rec(v+1);}}
 rec(0);return res;
}
let seed=270831;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>11)%n};
let checks=0;
for(let k=0;k<6000;k++){
 const q=2+rnd(2),n=1+rnd(4),m=2+rnd(4),d=Array.from({length:n},()=>rnd(m+1)).sort((x,y)=>x-y);
 if(d.reduce((x,y)=>x+y,0)>8)continue;
 const B=d.map(z=>Array.from({length:m},(_,j)=>j<z?0:rnd(q)));
 const a=predict(B,d,q),b=brute(B,d,q);if(a!==b)throw Error(JSON.stringify({B,d,q,a,b}));checks++;
}

console.log({checks});
```
