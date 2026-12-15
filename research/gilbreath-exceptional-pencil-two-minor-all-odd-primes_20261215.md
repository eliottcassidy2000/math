# Two derivative minors give the exceptional cut law at every odd prime dividing the weight

Use the primitive residue-difference flattening C of the marked wheel cut at the exceptional 135×165 split, and its reflected flattening C*. The [Ogg-bank detuning result](https://github.com/eliottcassidy2000/math/blob/cdc5de091dd1aa6cb2b7c9df0b74acfd07707afd/research/heraclitus_gilbreath_reflection_detuning_ogg_smith_and_rail_20261215.md) found one local Smith length v_p(t) on C+tC* for t divisible by the odd prime p in that bank. The same law holds **for every odd prime p** and every nonzero t∈p Z_p, with 134 unit slots. This does not classify odd-prime losses when t is a p-adic unit.

## Certificate

From the [primitive all-characteristic calculation](https://github.com/eliottcassidy2000/math/blob/6e9788e1019ddffeb445b8de83e6f878a234c53f/research/gilbreath-width45-integral-smith-torsion-versus-petersen.md), C has rank 134 with 133 unit Smith slots and one Smith slot 2. Thus 134 unit pivots persist in C+tC* at any odd p dividing t.

The first derivatives at t=0 of two maximal minors of C+tC* are −141681950 and −83712928, with gcd 2. To compute them, find the integer left-null vector v of C with v_3=1 (0-based). Replace row 3 by the linear combination with coefficients v in both matrices, a determinant-one row operation. At t=0 row 3 then vanishes, so a maximal minor's derivative is exactly that minor of the matrix formed by keeping all other rows of C and inserting v^T C* as its row 3. This avoids evaluating or interpolating any high-degree determinant polynomial. The following replay selects the two minors by deterministic column permutations and verifies the relation over the integers.

At an odd p dividing t, all maximal minors are multiples of t and at least one of the two displayed derivatives is a p-adic unit. Its minor is t times a unit at that prime, so the determinantal ideal has valuation v_p(t); the 134 unit pivots leave that valuation in one slot. This also identifies the gcd of *all* maximal-minor derivatives as 2: modulo 2 one replaced column cannot raise the rank of C from 133 to 135, so all the derivatives are even. The two-minor argument is made on the detuning pencil, not on the saturated width-45 handoff or the separate sign-splitting lattice.

Combining with the already verified 2-adic law, the part of the finite detuned cokernel supported **on primes dividing a nonzero integer t** has order |t| if t is odd and 2|t| if t is even, independently of Ogg membership. Other primes may enter for unit t and are not covered. The 3/4 rail can move those valuations without repairing the missing common sign at 21. No statement about square-gap offsets, actual prime counts, or absolute shtukas follows from the detuning certificate.

```js
const ps=[3,5,7,11,13,17],W=255255,ds=ps.map(p=>p-1),N=92160,P=65521;
const a=new Int32Array(N);
for(let u=1;u<W;u++){let j=0;for(const p of ps){let r=u%p;if(!r){j=-1;break;}j=j*(p-1)+r-1;}if(j>=0)a[j]=+((u-5141+W)%W>=127627);}
function contrast(x){let z=N;for(const b of ds){z/=b;for(let i=0;i<N;i+=b*z)for(let j=0;j<z;j++){const y=x[i+j+(b-1)*z];for(let k=0;k<b-1;k++)x[i+j+k*z]-=y;}}return x;}
function matrix(a){let A=Array.from({length:135},()=>new Int32Array(165));for(let j=0;j<N;j++){let z=j,K=[];for(let i=5;i>=0;i--){K[i]=z%ds[i];z=(z-K[i])/ds[i];}if(K.some((v,i)=>v>=ds[i]-1))continue;
  const r=(K[1]*5+K[2])*9+K[3],c=K[4]*15+K[5];A[r][c]=a[j];}return A;}
const A=matrix(contrast(a.slice())),B=matrix(contrast(a.slice().reverse()));
const mod=x=>(x%P+P)%P;
function inv(x){let y=1,k=P-2;while(k){if(k&1)y=y*x%P;x=x*x%P;k>>=1;}return y;}
const n=135,nc=165;
function elim(Y){let rank=0,C=[];for(let j=0;j<nc&&rank<n;j++){let i=rank;while(i<n&&!Y[i][j])i++;if(i===n)continue;[Y[i],Y[rank]]=[Y[rank],Y[i]];const z=inv(Y[rank][j]);for(let i=rank+1;i<n;i++)if(Y[i][j]){let t=Y[i][j]*z%P;for(let k=j;k<Y[i].length;k++)Y[i][k]=mod(Y[i][k]-t*Y[rank][k]);}rank++;C.push(j);}return {rank,C};}
const ext=A.map((r,i)=>Int32Array.from([...r,...Array.from({length:n},(_,j)=>+(i===j))],mod));if(elim(ext).rank!==134)throw Error('rank');
const w=ext[134].slice(nc);let v=null,idx=-1;
for(let i=0;i<n;i++)if(w[i]){let e=inv(w[i]);const u=Array.from(w,x=>{let z=x*e%P;return z>P/2?z-P:z;});if(!Array.from({length:nc},(_,j)=>u.reduce((s,x,k)=>s+x*A[k][j],0)).some(Boolean)){v=u;idx=i;break;}}
if(idx<0)throw Error('exact null');
const L=A.slice();L[idx]=Int32Array.from({length:nc},(_,j)=>v.reduce((s,x,k)=>s+x*B[k][j],0));
function det(M){let prev=1n,sgn=1n;for(let k=0;k<M.length-1;k++){let j=k;while(j<M.length&&!M[j][k])j++;if(j===M.length)return 0n;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn;}let p=M[k][k];for(let i=k+1;i<M.length;i++){const a=M[i][k];for(let j=k+1;j<M.length;j++)M[i][j]=(p*M[i][j]-a*M[k][j])/prev;M[i][k]=0n;}prev=p;}return sgn*M.at(-1).at(-1);}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
let G=0n;
for(let seed=1;seed<=12&&G!==2n;seed++){
 let z=seed;const C=Array.from({length:nc},(_,i)=>i);
 for(let i=nc-1;i>0;i--){z=(1664525*z+1013904223)>>>0;const j=z%(i+1);[C[i],C[j]]=[C[j],C[i]];}
 const Y=L.map(row=>Int32Array.from(C,j=>mod(row[j]))),ee=elim(Y);if(ee.rank!==n)throw Error('derivative rank');
 const D=det(L.map(row=>ee.C.map(k=>BigInt(row[C[k]]))));
 G=gcd(G,D);console.log(JSON.stringify({seed,idx,max:Math.max(...v.map(Math.abs)),D:D.toString(),G:G.toString()}));
}
```
