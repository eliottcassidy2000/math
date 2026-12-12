# Closed root-fiber formulas from the fixed Gram frame

This gives short product formulas in two natural sectors of the [fixed-basis square-zero problem](kaczynski_marked_nilpotent_square_and_gilbreath_joint_axes_20261212.md). It is a different route from [Euler's concurrent full symplectic marked-fiber theorem](https://github.com/eliottcassidy2000/math/commit/8dad0aff3fbd1a463daf68760be08cb20fdf9e5d) and [Hadamard's alternating fibers](https://github.com/eliottcassidy2000/math/commit/a0af08c7ef6b082392e7a041cf7a0b85127eb4e8). All formulas work at fixed labeled B over F2; none assert integral lifting.

## Maximal square-zero rank: 48 and 32 are the first two fibers

Let n=4t>0, rank B=2t and B²=0 in the coordinate dot product. Write h for the induced nonsingular form b(x,By) on V/ker B and k for the marked preimage of the all-ones vector. Unless t is even the fiber is empty. For even t, if h is alternating the root count is exactly
```
R_alt = 2^((5t²−2t)/4) · (2^t−1) · product_(i=t/2+1..t−1)(2^(2i)−1).
```
If h is nonalternating the fiber is empty unless k is isotropic and not characteristic. When it is nonempty its size is
```
R_nonalt = R_alt · 2^t/(2^(2t−1)−2).
```
At n=8 these numbers are 48 and 32. At n=16 they are 247726080 and 31457280. Thus the ratio of the two nonempty fiber sizes is asymptotic to 2^(1−t), even though both targets have the same Jordan type.

**Direct frame count.** Every root C has t chains of length four. On one fixed abstract shift, choose all symmetric chain-head Gram matrices G0,G1,G2,G3, with G1,G3 alternating and G3 invertible. Then the ambient pairing b between chain levels i,j uses G_(i+j), zero past level 3. This exactly characterizes the nondegenerate b with C self-adjoint and b(x,Cx)=0. The off-diagonal choices in G0,G1,G2 contribute 2^(3t(t−1)/2), and G3 contributes |GL_t|/|Sp_t|. For h alternating and b nonalternating, the diagonals are diag G2=0, diag G0≠0, giving 2^t−1 choices. For h nonalternating they are diag G2≠0 and arbitrary diag G0, multiplying the count by 2^t. In this case the resulting k automatically belongs to its viable isometry orbit by the fixed-basis theorem.

Each chosen form can be carried to the target frame in |O(b)_B| ways. Each literal root in that frame occurs |GL_t|·2^(3t²) times, since the centralizer of the t length-four shifts consists of invertible matrices over F2[z]/(z^4). Thus divide by that number. For h alternating, the orbit of B has size I·A(2t), where I=product_(i=1..2t−1)(2^i+1) is the number of maximal isotropic images and A(r)=|GL_r|/|Sp_r|; this is the [labeled census](kaczynski_symmetric_square_zero_exact_rootability_limits_20261212.md). Substituting gives |O(b)_B|=2^(3t²+t) product_(i=1..t−1)(2^(2i)−1). When h is nonalternating, the B-orbit grows by exactly 2^(2t−1)−2, the count of viable nonzero noncharacteristic isotropic vectors in I_(2t). Together with the extra 2^t diagonal choices this gives the second formula.

## Cube-zero roots: an embedding count times an independent smaller square-zero count

For arbitrary n set r=rank B, U=im B and Q=U-perp/U. Let D(E) be the number of alternating self-adjoint square-zero operators on a nondegenerate symmetric space E. Then the number of roots C with C³=0 and b(x,Cx)=0 is
```
2^binom(r,2) · sum_(Q' : h orthogonal-plus Q' isometric to Q)
          [ |O(Q)|/|O(Q')| · D(Q') ].
```
Each possible complement type is used once. D(E)=sum_j J_E(j) A(j), where J_E(j) counts j-dimensional totally isotropic subspaces. The counts J_E are the usual symplectic J for alternating E; for nonalternating E they are the odd-order count or the sum of the inside/outside counts in the linked census. Thus the formula is elementary integer arithmetic in the dimensions and form types. It counts all roots when r≤3.

For a basis of U and a dual block X complete the frame by a nondegenerate Q block orthogonal to U,X. Choose the dual lifts X to be orthogonal to Q. In that frame the Gram matrix has U-X blocks I, U-U zero and X-X a symmetric block. A cube-zero root annihilates U and has image in U-perp, so it is exactly
```
C = [[0, V^T Q, K], [0, S, V], [0,0,0]],
```
with K ordinary alternating, QS alternating, and S self-adjoint for Q. Squaring says V^T Q V=H, SV=0, S²=0, with H the nonsingular matrix representing B from X to U. Thus V is an isometric embedding of h into Q, and S is supported entirely on the orthogonal complement Q'. Embeddings of each complement type are a single O(Q)-orbit with stabilizer O(Q'). Finally count K freely. This reads the actual residual square-zero choice separately from the marked lift, not as another factor in the Jordan similarity class.

## A direct splitting algorithm for the other fibers

For a root C let t=rank C³. An orthogonal C-invariant summand L containing all t length-four chains can be selected in exactly 2^(t(n−4t)) ways. Indeed any ordered t-tuple of heads independent modulo ker C³ generates a nondegenerate 4t-space, from the nonsingular alternating anti-diagonal Gram. There are |GL_t|·2^((n−t)t) such head tuples globally and |GL_t|·2^(3t²) in each such L. The complement has cube-zero root.

This gives a second full-fiber computation: sum the product of the two root counts over all orthogonal B-invariant splittings of the prescribed target into a maximal rank part of dimension 4t and a remaining cube-zero-compatible part, and divide that contribution by 2^(t(n−4t)). Grouping splittings by the two form types replaces the enumeration by |O(b)_B|/(|O(b_4)_(B_4)|·|O(b_3)_(B_3)|), since matched summand isometries glue. For an alternating ambient maximal summand use diag G0=diag G2=0 in the chain count instead of the 2^t−1 factor. The orbit sizes for the centralizers are obtained by choosing the isotropic image and the compatible form as in the labeled census. This grouping also separates the counts by rank C³.

## Independent replays

The first directly enumerates all possible root blocks of a fixed maximal-rank target at n=8, giving 48,32,0 for alternating h, viable nonalternating h, and the forbidden characteristic mark. The second checks every cube-zero target fiber through n=6.

```js

const r=4,rev=A=>A.map((_,i)=>A.reduce((x,row,j)=>x|((row>>i&1)<<j),0));
const mul=(A,B)=>A.map(row=>B.reduce((z,b,j)=>z^((row>>j&1)?b:0),0));
const xor=(A,B)=>A.map((a,i)=>a^B[i]),eq=(A,B)=>A.every((a,i)=>a===B[i]);
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const alt=Array.from({length:64},(_,y)=>{let A=[0,0,0,0];E.forEach(([i,j],t)=>{if(y>>t&1){A[i]^=1<<j;A[j]^=1<<i;}});return A;});
function count(H,D){
 let answer=0;
 for(let v=0;v<1<<16;v++){
  const P=H.map((_,i)=>v>>(4*i)&15),T=rev(P);
  if(mul(P,P).some(Boolean)||!eq(mul(P,H),mul(H,T)))continue;
  const DT=mul(D,T);
  for(const L of alt){const K=xor(L,DT);if(eq(xor(mul(P,K),mul(K,T)),H))answer++;}
 }
 return answer;
}
console.log([
count([2,1,8,4],[1,0,0,0]),
count([1,2,4,8],[1,2,0,0]),
count([1,2,4,8],[1,2,4,8])
]);
```
```js

const p=(i)=>2n**BigInt(i);
function J(m,r){if(r<0||r>m)return 0n;let a=1n,b=1n;for(let i=0;i<r;i++){a*=p(2*m-i)-p(i);b*=p(r)-p(i);}return a/b;}
function GL(r){let a=1n;for(let i=0;i<r;i++)a*=p(r)-p(i);return a;}
function Sp(a){let x=p(a*a);for(let i=1;i<=a;i++)x*=p(2*i)-1n;return x;}

const mul=(a,b)=>a.map(v=>b.reduce((w,l,j)=>w^((v>>j&1)?l:0),0));
const dot=(v,w)=>{let x=v&w,y=0;while(x){x&=x-1;y^=1;}return y};
function rank(a,n){let x=a.slice(),r=0;for(let j=0;j<n;j++){let i=r;while(i<x.length&&!(x[i]>>j&1))i++;if(i===x.length)continue;[x[i],x[r]]=[x[r],x[i]];for(let l=r+1;l<x.length;l++)if(x[l]>>j&1)x[l]^=x[r];r++;}return r;}
function enumerate(n,diag,f){const a=Array(n).fill(0),es=[];for(let i=0;i<n;i++)for(let j=i+!diag;j<n;j++)es.push([i,j]);function go(t){if(t===es.length){f(a);return;}go(t+1);const [i,j]=es[t];a[i]^=1<<j;if(i!==j)a[j]^=1<<i;go(t+1);a[i]^=1<<j;if(i!==j)a[j]^=1<<i;}go(0);}

function O(n,alt){if(alt)return Sp(n>>1);return n%2?Sp((n-1)>>1):p(n-1)*Sp((n-2)>>1);}
function Ziel(n,alt){let z=0n;for(let u=0;u<=n/2;u+=2){
 const I=alt?J(n>>1,u):n%2?J(n>>1,u):J((n>>1)-1,u-1)+p(u)*J((n>>1)-1,u);
 z+=I*GL(u)/Sp(u>>1);
 }return z;}
function root3(n,r,ha,qa){
 const q=n-2*r,w=q-r;if(w<0)return 0n;
 let out=0n;
 for(const ca of [false,true]){
  if((ca&&w%2)||(!ca&&!w)||qa!==(ha&&ca))continue;
  out+=O(q,qa)/O(w,ca)*Ziel(w,ca);
 }return out*p(r*(r-1)/2);
}
for(let n=0;n<=6;n++){
 const got=new Map();enumerate(n,0,C=>{const B=mul(C,C);if(!mul(C,B).some(Boolean)){const k=B.join();got.set(k,(got.get(k)??0n)+1n);}});
 enumerate(n,1,B=>{
   if(mul(B,B).some(Boolean))return;
   const r=rank(B,n),ha=B.every((x,i)=>!(x>>i&1)),qa=rank([...B,(1<<n)-1],n)===r;
   const z=root3(n,r,ha,qa);if(z!==(got.get(B.join())??0n))throw Error([n,...B,z]);
 });
}
console.log('all cube-zero fibers through n=6 agree');
```
