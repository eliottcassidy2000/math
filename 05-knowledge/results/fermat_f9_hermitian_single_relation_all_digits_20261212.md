# A single Hermitian relation over F9 never lifts a second digit

Let k distinct projective forms ℓ_i over F9 span an s-dimensional subspace in an ambient dimension d≥2. Assume their ordinary squares are independent and their Hermitian norm forms ℓ_i^4 have just one relation. The latter can be chosen over F3, say σ, since the norm forms take values there. Put h=|support σ|, c=2(k−s)+1, ρ=1 when 3∤h and 0 otherwise, M=8k, E=2(d−1), and C_j=Z/3^j (C_0 trivial). The integral directional gluing quotient is
```
C_E^(M−k+1−2c+ρ) + C_(E−2)^(k−1+ρ) + C_(E−1)^(2c−2ρ).
```
This closes the first failed case of [the twisted quadratic test](fermat_direction_gluing_frobenius_twisted_quadratic_gate_20261212.md): the norm relation itself, and all additive relations that accompany it, are confined to the last digit. The norm's self-pairing can still determine whether a short factor loses another digit.

## Only the additive profiles and one norm at the first digit

Interpolate normalized F3-valued profiles over F9 by degrees 1 to 8. Different degrees give separate relations since all are below q. Degrees 1 and 3 are the additive profiles. For every other degree except 4, the base-three digits allow extraction of degree 2 or 6 by a directional Hasse coefficient, exactly as in the twisted test. Both give independent squares, degree 6 by Frobenius from degree 2. Degree 4 is the single norm relation. Thus the first digit has dimension c, namely the additive subspace of dimension 2(k−s) and the one profile tuple σ_i N(t), N(t)=t^4.

## The mod-nine lift obstruction is a three-step periodicity identity

First suppose a normalized relation f modulo 9 has additive reduction A_i. For a board shift w write u_i=ℓ_i(w). The normalized difference divided by 3 is a relation g modulo 3. By the description above it is additive plus σ_i N(t) times a common scalar λ(w). On each profile let Δ be translation by u_i minus the identity, so Δ³+3Δ²+3Δ=0 by order-three periodicity. Since Δ²f_i vanishes mod 3 and Δf_i(t)=f_i(u_i)+3g_i(t) mod 9, division gives
```
Δ²g_i = −A_i(u_i),       Δ²g_i = 2 λ(w) σ_i N(u_i).
```
Consequently A_i(u_i)=λ(w)σ_i N(u_i) in F3. Off the support this forces A_i=0. For any two support indices, their forms are independent, so u_i,u_j vary jointly over F9². When both are nonzero, the two ratios A_i(u_i)/(σ_i N(u_i)) and A_j(u_j)/(σ_j N(u_j)) are equal; fixing one and negating the other forces both zero. The support has at least two indices, so A=0 everywhere.

Now suppose a relation modulo 9 reduces to additive plus a nonzero norm component. Its normalized difference (without division) reduces to the polar form of that norm, hence to an additive relation. Choose a shift nonzero on one support direction. Its polar norm there is nonzero by nondegeneracy of the trace pairing. This contradicts the previous paragraph. Every relation modulo 9 therefore vanishes in its first digit. Reduction to mod 9 and repeated division by 3 show that at every depth it is exactly a first-digit relation moved to the last digit.

## Self-pairing and the integral answer

Apply the projection onto the directional wings as in [the earlier extension proof](fermat_direction_gluing_disjoint_circuits_extension_fields_20261212.md). The marginal image has c independent congruences, the relations in its dual. The synthesis kernel is k−1 constant directions of order 9 and c last-digit directions of order 3. Every normalized relation has sum zero on the label field, so constants are in the first-digit marginal subspace. For the relation directions themselves the relevant pairing is Σ_i Σ_t f_i(t)g_i(t). All terms involving an additive profile have degree at most 7, and sum to zero. The squared norm sums to −1, so the remaining entry is −Σ_i σ_i²=−h mod 3. This gives pairing rank ρ. Consequently k−1 long factors shorten by two digits from the constants. The c first marginal constraints shorten c long factors by one. Of the c synthesis relations, ρ shorten those already-short factors again and the other c−ρ shorten distinct long factors. As usual this follows by choosing a basis of the marginal subspace with its radical, and using its complementary pairing coordinates for the already-short factors. Constant vectors are independent of normalized relation directions because the latter vanish at zero.

## Two explicit checks on different support sizes

In q-adic pair notation a+3b for a+bi, i²=−1, start with the coordinate basis in each example. In dimension three add (4,1,1), (1,4,1), (1,1,4). It has h=6 and gives 29 mod 81, 14 mod 27, five mod 9. In dimension four add (8,6,7,4), (2,0,1,8), (2,4,8,5), (0,6,8,6). It has h=8 and gives 40 mod 729, 16 mod 243, eight mod 81. Both added bases are Hermitian orthonormal; their norm sums are equal to the coordinate norm sums. The independent square and conjugate ranks are verified below. The 6,561-point board in dimension four checks the nonzero pairing case; for comparison the earlier good six-direction board is also replayed. This is a finite integral calculation, not an ordinal partition result or an absolute shtuka.

```js
const add=(a,b)=>(a%3+b%3)%3+3*((Math.floor(a/3)+Math.floor(b/3))%3);
const neg=a=>(3-a%3)%3+3*((3-Math.floor(a/3))%3);
const mul=(a,b)=>{const x=a%3,y=a/3|0,u=b%3,v=b/3|0;return (x*u+2*y*v)%3+3*((x*v+y*u)%3);};
const conj=a=>a%3+3*((3-(a/3|0))%3);
const inv=a=>{for(let b=1;b<9;b++)if(mul(a,b)===1)return b;throw Error("inv");};
const dot=(a,b)=>a.reduce((s,v,i)=>add(s,mul(v,conj(b[i]))),0);
function rank(A){
 A=A.map(x=>x.slice());let r=0;
 for(let j=0;j<A[0].length&&r<A.length;j++){
 let i=A.findIndex((v,k)=>k>=r&&v[j]);if(i<0)continue;
 [A[r],A[i]]=[A[i],A[r]];
 for(let i=r+1;i<A.length;i++)if(A[i][j]){
 const c=mul(A[i][j],inv(A[r][j]));for(let k=j;k<A[i].length;k++)A[i][k]=add(A[i][k],neg(mul(c,A[r][k])));
 }r++;
 }return r;
}
const V=Array.from({length:729},(_,x)=>[x%9,x/9%9|0,x/81|0]).filter(a=>dot(a,a)===1);
const STD=[[1,0,0],[0,1,0],[0,0,1]];
const ranks=V=>[rank(V.map(v=>v.flatMap((a,i)=>v.slice(i).map(b=>mul(a,b))))),rank(V.map(v=>v.flatMap(a=>v.map(b=>mul(a,conj(b))))) )];
const mod=(a,n)=>(a%n+n)%n;
function calc(S){
 const p=3,q=9,d=S[0].length,N=q**d,n=N/q,E=2*(d-1);
 const P=Array.from({length:N},(_,x)=>{const a=Array.from({length:d},(_,i)=>Math.floor(x/q**i)%q);return S.map(v=>v.reduce((z,t,i)=>add(z,mul(t,a[i])),0));});
 const k=P[0].length,m=k*(q-1);
 const A=P.slice(1).map(u=>{const f=new Int32Array(m);u.forEach((v,i)=>{if(v)f[i*(q-1)+v-1]=1});return f;});
 const inv=(a,b)=>{let x=a,y=b,u=1,v=0;while(y){const t=Math.floor(x/y);[x,y]=[y,x-t*y];[u,v]=[v,u-t*v];}if(x!==1)throw Error("not a unit");return mod(u,b);};
 // Retain an image-generating subset after column elimination. Rows of A are columns of B.
 const hist={};let r=0;const order=Array.from({length:m},(_,i)=>i);
 for(;r<m;r++){
  let a=-1,b=-1,h=n;
  search:for(let i=r;i<A.length;i++)for(let j=r;j<m;j++){
   let v=A[i][order[j]];if(!v)continue;
   let f=1;while(v%p===0){v/=p;f*=p}
   if(f<h){a=i;b=j;h=f;if(f===1)break search;}
  }
  if(a<0)break;hist[h]=(hist[h]??0)+1;
  [A[a],A[r]]=[A[r],A[a]];[order[b],order[r]]=[order[r],order[b]];
  const c=order[r],v=inv(A[r][c]/h,n/h);
  for(let i=r+1;i<A.length;i++)if(A[i][c]){
   const f=(A[i][c]/h*v)%(n/h);
   for(let j=r;j<m;j++){const j0=order[j];A[i][j0]=mod(A[i][j0]-f*A[r][j0],n);}
  }
 }
 const wings=A.slice(0,r).map(f=>Array.from({length:k},(_,i)=>{
  const a=Array.from(f.slice(i*(q-1),(i+1)*(q-1)));return [mod(-a.reduce((x,y)=>x+y,0),n),...a];
 }));
 const B=P.map(x=>Int32Array.from(wings,f=>mod(x.reduce((s,t,i)=>s+f[i][t],0),n)));
 const ct=Array(E+1).fill(0);
 for(let u=0;u<r;u++){
  let a=-1,b=-1,v=E;
  fire:for(let i=u;i<N;i++)for(let j=u;j<r;j++){
    let x=B[i][j];if(!x)continue;
    let w=0;while(x%p===0){w++;x/=p;}
    if(w<v){[a,b,v]=[i,j,w];if(!w)break fire;}
  }
  if(a<0)break;
  ct[E-v]++;[B[a],B[u]]=[B[u],B[a]];
  for(let i=u;i<N;i++)[B[i][b],B[i][u]]=[B[i][u],B[i][b]];
  const h=p**v,y=inv(B[u][u]/h,n/h);
  for(let i=u+1;i<N;i++)if(B[i][u]){
   const z=(B[i][u]/h*y)%(n/h);
   for(let j=u;j<r;j++)B[i][j]=mod(B[i][j]-z*B[u][j],n);
  }
 }
return {ct,hist};}

const X=[[1,0,0],[0,1,0],[0,0,1],[4,1,1],[1,4,1],[1,1,4]], Y=[[1,0,0],[0,1,0],[0,0,1],[1,2,5],[1,5,2],[1,4,8]];
function uniform(S){return S.every((x,i)=>S.slice(i+1).every((y,j)=>S.slice(i+j+2).every(z=>rank([x,y,z])===3)));}
if(!uniform(X)||!uniform(Y)||ranks(X).join()!=="6,5"||ranks(Y).join()!=="6,6")throw Error("ranks");

const Z=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[8,6,7,4],[2,0,1,8],[2,4,8,5],[0,6,8,6]];
if(Z.slice(4).some((v,i)=>Z.slice(4).some((w,j)=>dot(v,w)!==Number(i===j)))||ranks(Z).join()!=="8,7")throw Error("Z rank");
const x=calc(X),y=calc(Y),z=calc(Z);
if(x.ct.join()!=="0,0,5,14,29"||y.ct.join()!=="0,0,5,12,31"||z.ct.join()!=="0,0,0,0,8,16,40")throw Error("Smith");
if(JSON.stringify(x.hist)!=='{"1":41,"3":7}'||JSON.stringify(y.hist)!=='{"1":42,"3":6}'||JSON.stringify(z.hist)!=='{"1":55,"3":9}')throw Error("marginal digits");
console.log(x,y,z);

```
