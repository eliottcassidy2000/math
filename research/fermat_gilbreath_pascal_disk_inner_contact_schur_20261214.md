# The inner Gauss-disk contact has an exact three-case Smith law

The [outer-shell boundary compression](https://github.com/eliottcassidy2000/math/blob/77149bcf8f206606fa8b0f5de14ac6109ceb7759/research/gilbreath_pascal_disk_boundary_smith_compression_odd_torsion_20261214.md) detects odd torsion near the outer contact. Look from the *opposite* side of the same dyadic square. There is an exact lower singular band, and after its first contact only three Smith laws are possible. The [marked shape-rank card](https://github.com/eliottcassidy2000/abstract-structures/blob/eefe653d7f35b2187c37df8b3e33d81fc3068ca6/abstract-concepts/pascal-shape-rank-young-gap-certificates.md) keeps a coordinate-relabeled lower-ideal observer distinct from the actual entrywise disk cut considered here.

Let p be a power of two, q=p/2, and p<R≤2p an integer radius. The matrix M_R on 0≤x,y<R has entries one iff x&y=0 and x²+y²<R². Use an **open** disk throughout. Write B_p for the uncut no-carry square of side p. Its tensor factor is [[1,1],[1,0]], unimodular with inverse factor [[0,1],[1,−1]]. In the low-low p×p block, bit disjointness implies x+y≤p−1, so **nothing** is cut. In the high-high block bit disjointness is impossible. Thus
\[
M_R=\begin{pmatrix}B_p&C\\C^\top&0\end{pmatrix},\quad
 C_{y,k}=1_{\{k\&y=0,\,(p+k)^2+y^2<R^2\}}.
\]
Integral block elimination gives exactly the nontrivial Smith data of the smaller matrix CᵀK_p C, up to harmless sign, where K_p=B_p⁻¹. This compression works throughout the entire dyadic strip. It applies even where the outer-shell center bound is not small.

Write C=(C₀;C₁) across y=q. Then K_p=[[0,K_q],[K_q,−K_q]], and the Schur complement (before the minus sign) is
\[
 C_0^\top K_q C_1+C_1^\top K_q C_0-C_1^\top K_q C_1 .
\]
If C₁ has t nonzero columns, the Schur matrix vanishes off their marked rows and columns. In particular its rank is at most 2t. More strongly, Smith reduction of the cross-rectangle between the t marked and the unmarked columns can be done by a change of basis and its transpose. This leaves at most t of the unmarked coordinates coupled. The whole nontrivial presentation has size at most 2t, with the remaining directions free.

## Exact zero band and all first-contact cases

For p<R<√5 q, C₁=0; the first candidate with y≥q is at x=p,y=q. Thus rank is exactly p and cokernel is free of rank R−p through the entire band. At R₀=floor(√5 q)+1, t≤2 and the first column's initial run in C₁ has length ℓ≤3, since R₀²<5q²+2√5q+1. For p≥32 the possibilities and **additional** Smith factors, beyond the p unit factors of B_p, are:
\[
\begin{array}{c|c|c}
(t,\ell)&\text{positive Schur Smith factors}&\text{free rank}\\
(1,1)&2&R_0-p-1\\
(1,2)&1,1&R_0-p-2\\
(2,3)&1,1&R_0-p-2 .
\end{array}
\]

**Derivation.** Put D=R₀²−5q². If t=1, ℓ≤2 because ℓ=3 requires D>4q+4 while the second column already enters for D>4q+1. If t=2 and ℓ=2, then 4q+1<D≤4q+4; since 5q²≡0 mod 4 and a square is 0 or 1 mod 4, the only candidate is D=4q+4. This would give R₀=2u and (u−1)(u+1)=q(5q/4+1). Here u is odd, one factor on the left has valuation 1 and the other v₂(q)−1, so R₀≡±2 mod q. But 2q+2<R₀<3q−2 for q≥16. Thus t=2 forces ℓ=3; its second marked column has just the y=q entry because the next candidate would exceed the first-contact radius bound.

In the q-cube let e_i be the marked basis. By the tensor inverse, K_q sends the runs e₀, e₀+e₁, e₀+e₁+e₂ respectively to
\[
e_{q-1},\quad e_{q-2},\quad e_{q-2}+e_{q-3}-e_{q-1}.
\]
The term C₁ᵀK_q C₁ is zero because these tiny input supports have no pair whose OR is q−1. In the first case C₀ᵀe_(q−1) is e₀: disjointness allows just the k=0 column. The Schur block is [2]. In the second case C₀ᵀe_(q−2) is e₀+e₁. The needed k=1 entry is in the disk since its norm squared at y=q−2 is 5q²+5, smaller than the norm at x=p,y=q+1 that admitted ℓ=2. This gives [[2,1],[1,0]], determinant −1. In the third case C₀ᵀ on the three-term combination gives e₀+e₁+e₂. The k=2 entry at y=q−3 is in because its squared norm 5q²+2q+13 is below 5q²+4q+4. The other upper column gives e₀. The nonzero block is [[2,2,1],[2,0,0],[1,0,0]] with rank two and a minor −1. This proves all three Smith types exactly. The predicates use integer squares, so the classification does not rely on approximate distances at large scales.

## Separate exact prime observer

At p=128,R₀=144 and p=256,R₀=287 the first contact has the same two unit Schur factors. Nevertheless the XOR of the actual signs from the newly admitted C₁ sites and their transposes is respectively **1 and 0** on the genuine prime chart (use the first 2p+1 primes starting at 2, retain signs only at outputs 2 mod 4). At p=128 only the marked site (128,64) has an active sign and it is negative. The p=1024,R₀=1145 case has the nonunit factor 2 and XOR 1, while p=64,R₀=72 has the same nonunit factor and XOR 0. The Smith law therefore does not price the actual next bit, much less integer height. In exact search through p=2³²⁰ the first two-column type occurs at p=2⁵⁴. This last search is only an illustration, not an infinite distribution claim.

## Replay

```js

function isqrt(n){let lo=0n,hi=1n;while(hi*hi<=n)hi*=2n;while(hi-lo>1n){const m=(hi+lo)>>1n;if(m*m>n)hi=m;else lo=m;}return lo;}
function typ(p){const q=p/2n,R=isqrt(5n*q*q)+1n;return {R,t:isqrt(R*R-q*q-1n)-p+1n,l:isqrt(R*R-p*p-1n)-q+1n};}
const pc=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
function direct(p,R){
 const r=R-p, s=Math.log2(p);
 const C=Array.from({length:r},(_,k)=>Array.from({length:p},(_,y)=>+(!(k&y)&&y*y+(p+k)**2<R*R)));
 const D=Array.from({length:r},()=>new Int32Array(r));
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((x|y)===p-1){
   const e=(pc(x)+pc(y)+s)%2?-1:1;
   for(let i=0;i<r;i++)if(C[i][x])for(let j=0;j<r;j++)if(C[j][y])D[i][j]+=e;
 }
 return D.map(a=>Array.from(a));
}
const mins={};for(let s=5;s<=320;s++){const p=1n<<BigInt(s),{R,t,l}=typ(p);const flag=t+":"+l;
 if(!["1:1","1:2","2:3"].includes(flag))throw Error("thin case");
 if(!(flag in mins))mins[flag]=s;
 if(s<=8){
  const r=Number(R-p),out=direct(Number(p),Number(R)),expected=Array.from({length:r},()=>Array(r).fill(0));
  expected[0][0]=2;
  if(l===2n)expected[0][1]=expected[1][0]=1;
  if(out.some((row,i)=>row.some((v,j)=>v!==expected[i][j])))throw Error("direct Schur");
 }
}
if(mins["2:3"]!==54)throw Error("first two-column case");


function signFixture(p,R){
 const q=p/2, M=2*p,c=new Uint8Array(20*M),pr=[];
 for(let x=2;pr.length<M+1;x++)if(!c[x]){pr.push(x);for(let j=x*x;j<c.length;j+=x)c[j]=1;}
 let a=pr.slice(1).map((v,i)=>v-pr[i]),active=[],marked=[];
 for(let t=0;a.length>1;t++){
  const x=t+1,n=a.slice(1).map((z,j)=>Math.abs(z-a[j]));
  for(let y=0;y<n.length;y++)if(x<R&&y<R&&((x>=p&&y>=q&&y<p)||(y>=p&&x>=q&&x<p))&&!(x&y)&&x*x+y*y<R*R){
    marked.push([x,y]);if(n[y]%4===2)active.push([x,y,+(a[y+1]<a[y])]);
  }
  a=n;
 }
 return {p,R,marks:marked,active,xor:active.reduce((a,b)=>a^b[2],0),prime:pr.at(-1)};
}

console.log(mins,...[[64,72],[128,144],[256,287],[1024,1145]].map(([p,R])=>signFixture(p,R)));

```
