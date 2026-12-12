# Every labeled graph square is one marked symplectic square

For a symmetric target G over F₂ in its prescribed vertex basis, a graph root means symmetric zero-diagonal A with A²=G. The [zero-diagonal dictionary](https://github.com/eliottcassidy2000/math/commit/7c7d399495c4a683b0353c9b5bf46333ebef5ed2) and [primary exponent-two reduction](https://github.com/eliottcassidy2000/math/commit/99810cf1c7d8d0048c14247a8e00edfc21e092b6) give distinct covered classes. Here is a reduction for **arbitrary targets** to a symplectic alternating root with one prescribed arrow, followed by an exact construction and fiber count whenever the **corrected symplectic target** is semisimple. This criterion is on the corrected target, not the primary exponents of G. An explicit 11-label witness below has an exponent-three primary in G and exactly two roots.

## The arbitrary marked reduction

Write c=1, d=diag G, and use the ordinary dot product. Reject cᵀd≠0, since any A has diag(A²)=Ac and cᵀAc=0. A symplectic alternating operator means self-adjoint for the symplectic form with zero associated diagonal, i.e. B(w,Sw)=0.

* **Even order:** set J=I+ccᵀ and B(x,y)=xᵀJy. Then graph roots correspond bijectively to symplectic alternating S satisfying
  ```
  S²=U=J(G+ddᵀ),   S c=d,   A=J S.
  ```
  In fact S=JA=A+c dᵀ, and expanding S² with Ad=Gc gives G+ddᵀ+c(Gc)ᵀ, the displayed U. Conversely S c=d and self-adjointness give cᵀS=dᵀ and dᵀS=(Gc)ᵀ, since Sd=Uc=JG c. Expanding (JS)² recovers G. The target U is B-alternating since JU=G+ddᵀ.
* **Odd order:** put W=c⊥ with its nonsingular alternating dot form, and let P be projection onto W. Write e=Gc in W. The correspondence now is
  ```
  S²=U=P G|_W + d d*,   S d=e;
  A c=d,   A w=S w + (d·w)c.
  ```
  The target is alternating on W after its displayed correction. The two block equations for A² on the line c and W are exactly the two requirements on S. The odd form has no extra root parameters after this step.

Thus both orders give a target U and a single prescribed arrow S p=t, with (p,t)=(c,d) or (d,e). This does not yet classify arbitrary nonsemisimple U.

## Exact semisimple criterion and the number of roots

Orthogonally split U by irreducibles. In a semisimple primary, work in its field K of size q, with symplectic form b supplied by the [trace pairing](https://github.com/eliottcassidy2000/math/commit/90efd63b1bb460d1d8f1b62042fb47ba019cece9). The K-form is alternating: apply binary alternation to scalar multiples and use the trace pairing. Write λ for U's scalar, s=√λ, and let p,t be the projections of the marks to that component. Put z=t−sp. The remaining unknown T=S−sI must be b-alternating, T²=0 and Tp=z.

* If z=0 there is always a choice (T=0).
* If z≠0, require p,z linearly independent over K and b(p,z)=0. Necessity follows from nilpotence and alternation. For sufficiency choose w with b(p,w)=1 and b(z,w)=0 and set T(x)=z b(w,x)+w b(z,x). Its image is isotropic and it sends p to z. These tests on every primary give the labeled decision.

For the count let D be the K-dimension of the primary. Write J_q(D,l) for the number of l-dimensional isotropic subspaces of a D-dimensional symplectic space, and E_q(l) for the number of invertible alternating l×l matrices. Explicitly
```
J_q(D,l) = ∏_(0≤i<l) (q^(D−i)−q^i)/(q^l−q^i),
E_q(2j) = |GL_(2j)(q)|/|Sp_(2j)(q)|,  E_q(odd)=0.
```
Impossible dimensions have count zero. For nonzero p define C_q(D,l)=J_q(D−2,l−1)+q^l J_q(D−2,l), the isotropic subspaces contained in p⊥: separate those containing p and lift the others from p⊥/⟨p⟩ by an arbitrary section. Then the contribution of each even image rank l is:

| Mark condition | Number |
|:---|:---|
| p=z=0 | J_q(D,l) E_q(l) |
| p≠0, z=0 | C_q(D,l) E_q(l) |
| z≠0, passing the decision test, l≥2 | [J_q(D−2,l−1)−C_q(D−2,l−1)] E_q(l)/(q^(l−1)−1) |

Sum over l and multiply over primaries. Indeed the image L of T is isotropic and the kernel is L⊥. For a fixed basis of L, the operator is parameterized uniquely by an invertible alternating matrix C. When z=0, choose L in p⊥. Otherwise require L to contain z but not lie in p⊥; pass to z⊥/⟨z⟩ to count precisely the subspaces in the third row. The mark requires C to send one given nonzero coordinate covector to one chosen nonzero vector annihilated by it. The group fixing the covector acts transitively on those q^(l−1)−1 outputs and acts by congruence on invertible alternating matrices, giving the third-row factor. Neither the construction nor the count changes the prescribed labels of G.

## Exact replay and a genuinely new primary example

The replay verifies root multiplicities of all symmetric targets through five labels in the semisimple-corrected regime; at six labels compare every realized target in that regime plus 4,096 deterministic target samples, against exhaustive graph enumeration. In the final example (row values as binary bitmasks), G has minimal polynomial X³(X³+X²+1), but U has minimal polynomial X(X³+X²+1). The formula gives exactly two roots, one of which is supplied explicitly. Thus this extends beyond the previous test by primary exponent of G.

```js

const parity=x=>{let z=0;for(;x;x&=x-1)z^=1;return z;},dot=(x,y)=>parity(x&y);
function ap(A,x){let z=0;for(let i=0;i<A.length;i++)if(x>>i&1)z^=A[i];return z;}
const sq=A=>A.map(x=>ap(A,x)), key=A=>A.join(), deg=x=>31-Math.clz32(x);
function red(a,p){while(a&&deg(a)>=deg(p))a^=p<<(deg(a)-deg(p));return a;}
function evaluate(U,f,x){let y=0;for(;f;f>>=1,x=ap(U,x))if(f&1)y^=x;return y;}
const ir=[2,3];
for(let x=4;x<128;x++)if(!ir.some(p=>2*deg(p)<=deg(x)&&!red(x,p)))ir.push(x);
const pwr=(q,e)=>BigInt(q)**BigInt(e);
function J(n,l,q){
 if(l<0||l>n/2)return 0n;
 let a=1n,b=1n;
 for(let i=0;i<l;i++){a*=pwr(q,n-i)-pwr(q,i);b*=pwr(q,l)-pwr(q,i);}
 if(a%b)throw Error("Gauss count");return a/b;
}
function E(l,q){
 let a=1n,b=pwr(q,(l/2)**2);
 for(let i=0;i<l;i++)a*=pwr(q,l)-pwr(q,i);
 for(let i=1;i<=l/2;i++)b*=pwr(q,2*i)-1n;
 if(a%b)throw Error("alternating count");return a/b;
}
function reduced(G){
 const n=G.length,c=(1<<n)-1,d=G.reduce((z,x,i)=>z|((x>>i&1)<<i),0),h=ap(G,c);
 if(parity(d))return null;
 if(n%2===0){
  const U=G.map((x,i)=>{const y=x^((d>>i&1)?d:0);return y^(parity(y)?c:0);});
  return [U,c,d];
 }
 const U=Array.from({length:n-1},(_,i)=>{
  const v=(1<<i)|(1<<(n-1)),y=ap(G,v),z=y^(parity(y)?c:0)^(dot(d,v)?d:0);
  return z&((1<<(n-1))-1);
 });
 return [U,d&((1<<(n-1))-1),h&((1<<(n-1))-1)];
}
function count(G){
 const R=reduced(G);if(!R)return 0n;const [U,c,d]=R,n=U.length,B=(u,v)=>dot(u,v)^(parity(u)&parity(v));
 const X=[];
 for(const f of ir)if(deg(f)<=n){
  const K=Array.from({length:1<<n},(_,i)=>i).filter(i=>evaluate(U,f,i)===0);
  if(K.length>1)X.push([deg(f),K]);
 }
 if(X.reduce((a,[_,K])=>a*K.length,1)!==1<<n)return null;
 function rec(i,s,T){
  if(i===X.length){if(s===c||s===d){pieces.set(s,T.slice());}return;}
  for(const v of X[i][1]){T.push(v);rec(i+1,s^v,T);T.pop();}
 }
 const pieces=new Map();rec(0,0,[]);
 let all=1n;
 for(const [i,[f,K]] of X.entries()){
  const D=Math.log2(K.length)/f,q=2**f,p=pieces.get(c)[i],t=pieces.get(d)[i];
  let u=ap(U,p);for(let j=1;j<2**(f-1);j++)u=ap(U,u);const e=t^u;
  const orbit=[];u=p;for(let j=0;j<f;j++){orbit.push(u);u=ap(U,u);}
  let space=[0];for(const v of orbit)space.push(...space.map(w=>w^v));
  if(e&&(!p||space.includes(e)||orbit.some(v=>B(v,e))))return 0n;
  const contain=(n,l)=>J(n-2,l-1,q)+pwr(q,Math.max(l,0))*J(n-2,l,q);
  let z=0n;
  for(let l=0;l<=D/2;l+=2){
   if(e){if(l>=2)z+=(J(D-2,l-1,q)-contain(D-2,l-1))*E(l,q)/(pwr(q,l-1)-1n);}
   else z+=(p?contain(D,l):J(D,l,q))*E(l,q);
  }
  all*=z;
 }
 return all;
}
for(let n=1;n<=6;n++){
 const E=Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,j+i+1])).flat();
 const mat=(a,b)=>{const G=Array(n).fill(0);E.forEach(([i,j],k)=>{if(a>>k&1){G[i]|=1<<j;G[j]|=1<<i;}});return G.map((x,i)=>x|((b>>i&1)<<i));};
 const F=new Map();
 for(let a=0;a<1<<E.length;a++){const G=sq(mat(a,0)),k=key(G);F.set(k,(F.get(k)??0n)+1n);}
 let checked=0,yes=0;
 function audit(G){const s=count(G);if(s===null)return;checked++;if(s)yes++;if(s!==(F.get(key(G))??0n))throw Error(JSON.stringify({n,G,s:String(s),want:String(F.get(key(G)))}));}
 if(n<6)for(let a=0;a<1<<E.length;a++)for(let b=0;b<1<<n;b++)audit(mat(a,b));
 else{
  for(const k of F.keys())audit(k.split(",").map(Number));
  let s=27470;
  for(let i=0;i<4096;i++){s=(Math.imul(s,1664525)+1013904223)>>>0;audit(mat(s&32767,(s>>>15)&63));}
 }
 console.log({n,checked,yes});
}

const A=[1138,2021,794,52,653,331,1827,786,1766,470,323],G=sq(A);
const U=reduced(G)[0];
function minimal(M){
 const n=M.length,W=new Map();let P=Array.from({length:n},(_,i)=>1<<i);
 for(let k=0;k<=n;k++){
  let s=P.reduce((v,x,i)=>v|(BigInt(x)<<BigInt(n*i)),0n),p=1<<k;
  while(s){const b=s&-s;if(!W.has(b)){W.set(b,[s,p]);break;}
   const [v,w]=W.get(b);s^=v;p^=w;}
  if(!s)return p;P=P.map(u=>ap(M,u));
 }
}
if(minimal(G)!==104||minimal(U)!==26||count(G)!==2n)throw Error("cubic primary witness");

```
