# Forbidding constants raises the shared shear-selector budget to five and eight

Keep the marked coordinate shears of the [affine threshold](https://github.com/eliottcassidy2000/math/commit/c3a886d2d40d1cfa5d7fb5f16232e741c8b549ba). Require the added forms to be homogeneous linear forms over the integers. In dimensions four and five, when at least three axes are marked, the exact shared all-prime counts are **five** and **eight**, respectively. All witnesses have coefficients in {0,1}. The lower bounds use characteristic two alone. The contrast with the affine minima (four and five) comes from deleting the option of constant offsets.

## Dimension-wide obstruction

Suppose d homogeneous forms repair d-dimensional shears, with at least three marked axes, and d≥4. Reduce mod 2. At each marked singleton e_i, at least d−1 forms must be active. Hence its column has at most one zero. In fact **all d columns are distinct**: equal columns would survive together in the missing-coordinate projection at some third marked axis, preventing full rank there.

At least two marked columns therefore have one zero, with zeros in distinct rows. Take x to be the sum of the two corresponding marked coordinate vectors. Exactly two repair rows are now active. Every missing-coordinate column is either all ones or has its unique zero in a different row. On missing coordinates the two active repair rows are identical, of rank at most one. There are d−2≥2 missing directions. This contradiction excludes d homogeneous forms, regardless of integer coefficient height. The earlier affine bound already excludes fewer than d.

## Witnesses and finite-prime audit

In dimension four, use x_i+x_j for the four edges of a cycle and the sum of all four coordinates. At a singleton on a marked hyperplane, the cycle sees the two neighboring missing coordinates, and the full sum supplies the remaining direction. At support size at least two, every missing coordinate has a cycle neighbor in the support, so the corresponding edge form supplies that missing direction with a nonzero value. This works over every field.

In dimension five use binary supports with masks **3, 5, 9, 18, 20, 26, 28, 31**, least significant bit for x_1. Checking every point over F_2,F_3,F_5,F_7 suffices here. To see this, fix a possible support S containing a marked i, and a set Z of vanishing added forms. The bad condition is that the rows outside Z have deficient rank projected to the missing directions, and the zero equations on coordinates in S are consistent with x_i=-1. We allow other coordinates of S to vanish: the true missing set can only increase, and a deficient projection remains deficient. The rank tests are therefore exact. Their determinants are 0/1 minors of order at most five, including x_i's coefficient row. In the augmented test the constant column is supported in this one pin row, so an augmented minor expands to a smaller 0/1 minor. The binary form of Hadamard's determinant bound follows by bordering a k×k 0/1 matrix and converting to a ±1 matrix of order k+1: its absolute determinant is at most (k+1)^((k+1)/2)/2^k. For k≤5 this is at most 6.75. No nonzero minor can disappear at 7 or at a larger prime. These ranks are also invariant under residue-field extension; in each fixed prime, a consistent linear system over the prime field has a point over the prime field. Thus checking 7 covers the generic case, and 2,3,5 cover all exceptional possibilities.

## Exact replay for dimension five

The binary read enumerates seven distinct nonzero supports with at least three marks (take the first three). Any smaller bank can be padded to seven, and duplicate forms cannot help. The finite-field read then checks the eight-form witness for all five marks.

```js
const U=31,pop=[0];
for(let x=1;x<=U;x++)pop[x]=1+pop[x&(x-1)];
const X=Array.from({length:U-1},(_,i)=>i+1)
  .filter(x=>x&7).sort((a,b)=>pop[a]-pop[b]);
const A=X.map(x=>Array.from({length:32},(_,v)=>pop[v&x]&1?v&~x:0));
const stack=new Uint8Array(7),basis=new Uint8Array(5);
function binaryGood(){
 for(let j=0;j<X.length;j++){
  basis.fill(0);let s=5-pop[X[j]],a=A[j];
  for(let i=0;i<7;i++){
   let v=a[stack[i]];
   while(v){let bit=31-Math.clz32(v);if(basis[bit])v^=basis[bit];else{basis[bit]=v;s--;break;}}
   if(!s)break;if(6-i<s)return false;
  }
  if(s)return false;
 }
 return true;
}
function sub(n,j){
 if(j===7){if(binaryGood())throw Error("seven-form survivor");return;}
 for(let x=n;x<=25+j;x++){stack[j]=x;sub(x+1,j+1);}
}
sub(1,0);
function rank(R,p,s){
 let k=0;
 for(let j=0;j<s&&k<R.length;j++){
  let i=R.findIndex((v,t)=>t>=k&&v[j]);if(i<0)continue;
  [R[i],R[k]]=[R[k],R[i]];
  for(let i=k+1;i<R.length;i++){let c=R[i][j];if(c)
   for(let z=j;z<s;z++)R[i][z]=((R[i][z]*R[k][j]-R[k][z]*c)%p+p)%p;}
  k++;
 }
 return k;
}
const B=[3,5,9,18,20,26,28,31];
for(const p of [2,3,5,7])for(let t=0;t<p**5;t++){
 const x=Array.from({length:5},(_,i)=>Math.floor(t/p**i)%p);
 const J=x.flatMap((v,i)=>v?[]:[i]);
 if(!J.length||!x.includes(p-1))continue;
 const R=B.filter(v=>x.reduce((s,z,i)=>s+((v>>i)&1)*z,0)%p)
          .map(v=>J.map(i=>v>>i&1));
 if(rank(R,p,J.length)!==J.length)throw Error("bad residue");
}
```

These are finite tangent-selection results, not a global height estimate or a descent theorem.
