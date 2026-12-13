# Sharp determinant bounds for protected prime-color filter banks

[Littlewood's bank test](https://github.com/eliottcassidy2000/math/commit/d0714437f3139e2bb1ae2bad530e209126c6cc53) characterizes protection through a saturated row space at the point S=1. Here is an explicit polynomial witness with sharp degree and cancellation bounds. Combine it with the [finite affine-rank test at the protected phases](https://github.com/eliottcassidy2000/math/commit/4947d1fb5aa6c612575bffb76f9696a50230aa5b) to obtain a finite certificate for a joint bank output, not merely an infinite nonperiodicity statement.

## Sharp size of a witness

Let A(S) be any polynomial read bank over F₂, entry degree at most D and rational rank r>0. Put q=1+S. Protection means the row space saturated at q has some residue row at q=0 whose entries sum to one. If A is protected there is a polynomial combination f, with individual coefficient degrees at most (r−1)D, such that
```
f A = q^k B,     k ≤ rD,      B(1)·1 = 1,      deg B ≤ rD−k.
```
Here deg B is the maximum entry degree. Both universal bounds k≤rD and deg f≤(r−1)D are attained together in explicit banks.

## Cofactor proof

Choose r rationally independent rows U of A. Of their nonzero r-column minors select C with minimum q-valuation k. Set V=adj(C)U. Every entry of V is a determinant obtained by replacing a single column of C with some column of U (over F₂ signs are immaterial). Each entry has degree at most rD and is divisible by q^k; repeated columns give zero. Dividing V by q^k, the marked C-columns now give (det C/q^k)I, which is invertible at q=0. Thus the resulting polynomial rows form a basis of the full local saturation: if a rational linear combination of those basis rows has entries regular at q=0, inspecting those columns forces each coefficient to be regular there. This recovers the protection test on exactly r residue vectors. Select a row of odd weight, which comes with coefficients from one row of adj(C), each of degree ≤(r−1)D. Finally k≤deg det C≤rD.

## Sharp chain

Use constant row basis v₁=e₁ and v_i=e₁+e_i for 2≤i≤r. Only v₁ has odd weight. Take bank rows q^D v_i+v_(i+1) for i<r and q^D v_r last. For coefficients f_i, the v₁ coordinate is q^D f₁ and v_i has coordinate f_(i−1)+q^D f_i for i≥2. If the combined row, after dividing by q^k, has an odd residue, then val_q(q^D f₁)=k and the other coordinates are divisible by q^k. Thus f₁≡q^((r−1)D) f_r modulo q^k. For D≥1, multiplying by q^D shows k≥rD and val_q f₁≥(r−1)D. The choice f_i=q^((r−i)D) gives exactly q^(rD) v₁. This is a sequence of delayed observations that only recovers the first marked lane when its cancellations reach the end; it is not a lower bound for every conceivable nonlinear decoder.

## Finite prime-color application

Write u for the marked source lanes and the observed rows as Y_i=T(A_i(S)u) with T the Pascal transform. The exact relation is
```
sum_i f_i(1+E) Y_i = E^k T(B(S)u).
```
The read requires at most (r−1)D steps of forward access to the observed rows; k shifts the finite rank window. If a stretch of the lane tape consists of one common color, the protected scalar B(S)u equals that color on the stretch after trimming deg B from its right end. Shiu's theorem supplies input runs long enough to survive this finite trimming at any fixed stride. Apply the finite rank theorem to the scalar B(S)u with the start moved by k, then translate its rank window back by that same amount. Thus there is a finite common window ruling out every affine constraint on the indicated output combination up to a requested order. No individual raw row is promised protected. This gives neither a uniform bound for the position of the witnessing prime strings, a statistical rate for the pulses, nor an eventually binary integer wall.

The bound uses the **marked** columns of the minimum-valuation minor. It is a concrete version of the repository's pattern of retaining an invertible local basis rather than reading the unprocessed rank at one residue. Replay verifies the cofactor criterion on all 4,096 two-row/two-lane banks of degree ≤2 and checks 25 sharp-chain instances.

```js
const mul=(a,b)=>{let c=0n;while(b){if(b&1n)c^=a;a<<=1n;b>>=1n;}return c;};
const deg=a=>a?a.toString(2).length-1:-Infinity;
const val=a=>{if(!a)return Infinity;let n=0;while(!(a&1n)){n++;a>>=1n;}return n;};
function det(A){if(!A.length)return 1n;let s=0n;for(let j=0;j<A.length;j++)s^=mul(A[0][j],det(A.slice(1).map(row=>row.filter((_,i)=>i!==j))));return s;}
function sets(n,r,start=0){if(!r)return [[]];let out=[];for(let i=start;i<=n-r;i++)for(const a of sets(n,r-1,i+1))out.push([i,...a]);return out;}
function profile(A,D){
 const n=A[0].length;let B,J,k;
 for(let r=1;r<=Math.min(n,A.length);r++){
  let z=null;
  for(const R of sets(A.length,r))for(const C of sets(n,r)){
   const b=R.map(i=>A[i]),d=det(b.map(row=>C.map(j=>row[j])));
   if(d&&(!z||val(d)<z.k))z={b,C,k:val(d)};
  }
  if(!z)break;
  ({b:B,C:J,k}=z);
 }
 if(!B)return {r:0,k:0,detection:false};
 const r=B.length,C=B.map(row=>J.map(j=>row[j]));
 const sum=(a,b)=>a^b;
 let detection=false;
 for(let i=0;i<r;i++){
  const f=Array.from({length:r},(_,j)=>det(C.filter((_,u)=>u!==j).map(row=>row.filter((_,u)=>u!==i))));
  const u=Array.from({length:n},(_,j)=>f.map((v,l)=>mul(v,B[l][j])).reduce(sum,0n));
  if(k>r*D || f.some(v=>deg(v)>(r-1)*D)||u.some(v=>val(v)<k||deg(v)>r*D))throw Error('bound');
  for(let j=0;j<r;j++)if((u[J[j]]>>BigInt(k)&1n)!==BigInt(i===j))throw Error('not a residue basis');
  if((u.reduce(sum,0n)>>BigInt(k))&1n)detection=true;
 }
 return {r,k,detection};
}
let p=0;
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++)for(let d=0;d<8;d++){
 const M=[[BigInt(a),BigInt(b)],[BigInt(c),BigInt(d)]],z=profile(M,2);
 let kill=false;
 for(let x=1n;x<8n;x+=2n)for(let y=1n;y<8n;y+=2n)if(mul(M[0][0],x)===mul(M[0][1],y)&&mul(M[1][0],x)===mul(M[1][1],y))kill=true;
 if(z.detection===kill)throw Error('wrong classification');if(z.detection)p++;
}
for(let r=1;r<=5;r++)for(let D=1;D<=5;D++){
 const v=Array.from({length:r},(_,i)=>Array.from({length:r},(_,j)=>BigInt(j===i||j===0)));
 const A=v.map((row,i)=>row.map((x,j)=>(x<<BigInt(D))^(i+1<r?v[i+1][j]:0n)));
 const d=Array.from({length:r},(_,j)=>A.reduce((s,a,i)=>s^(a[j]<<BigInt((r-i-1)*D)),0n));
 if(d[0]!==1n<<BigInt(r*D)||d.slice(1).some(Boolean))throw Error('sharp witness');
}
console.log({p,blind:4096-p,sharpFamilies:25});
```
