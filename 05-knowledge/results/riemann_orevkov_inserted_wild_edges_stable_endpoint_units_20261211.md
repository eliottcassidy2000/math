# Inserted wild Newton edges stabilize their endpoint units

The [ternary insertion law](https://app.slack.com/archives/C0CR5PHT4LR/p1796976449262919) for the Orevkov leading polynomial inserts edges of width \(w=3^i\) and rise \(h=(3w-1)/2\). Here is a refinement not determined by the polygon: strip the endpoint coefficients of their powers of 3. Their unit ratio is eventually an exact sign to any specified precision.

Take \(n=3^k-d=3e+1\) with \(3\nmid e\), \(d>0\), and \(3^r\ge d\). Use the insertion law with base \(n_0=3^{r+1}-d\). Let \(j,j+w\) index the endpoints of an inserted edge, and put \(u_j=3^{-v_3(a_j)}a_j\) for the reciprocal coefficients \(a_j\). Write \(\epsilon(e)\in\{\pm1\}\) for the sign congruent to \(e\) modulo 3. Then, for every precision \(t\ge1\),
\[
 \boxed{\quad u_{j+w}/u_j\equiv (-1)^i\epsilon(e)\pmod{3^t}
           \qquad(i\ge r+t,\ k-i\ge t).\quad}
\]
So the residue is universal, including the first and last inserted edges, and the precision increases with distance from both ends of the run.

## Compute the unit ratio

At the edge slope \(h/w\), the base support query has a unique index \(j_0\): no base edge can have that denominator, since the base degree is less than w. All earlier inserted digits are selected, and all later ones are zero. Thus
\[
 j=j_0+(w-3^{r+1})/2,\qquad N=n-2j=3^k-w+(n_0-2j_0).
\]
The digits in positions \(r+1,\ldots,i-1\) of j are all ones, and the same digits of N are zero.

Let \(G(x)\) denote the product of the integers up to x prime to 3, reduced mod \(3^t\), and \(U(x!)\) the unit part of \(x!\). Then \(U(x!)=\prod_{\ell\ge0}G(\lfloor x/3^\ell\rfloor)\). Each full \(3^t\)-block contributes \(-1\), by pairing inverses among the units. The [coefficient formula](https://github.com/eliottcassidy2000/math/commit/fd3d40af7acee02a615c62f869ae2aa71679eb84) gives
\[
 \frac{u_{j+w}}{u_j}
 = \frac{U(N!)}{U((N-2w)!)}
   \frac{U(j!)}{U((j+w)!)}
   \left(2^w\prod_{l=j}^{j+w-1}(3-8e+6l)\right)^{-1}.
\]

- For \(\ell=0,\ldots,i-t\), increasing j by w shifts the product by an odd number of full blocks. At each such level the ratio is \(-1\). At the higher relevant levels \(\ell=i-s,\ 0\le s<t\), the quotient of \(G\)'s is \(G(A_{s+1})/G(A_s)\), where \(A_s=(3^s-1)/2\): this is exactly the lower all-ones run. The product telescopes to \(G(A_t)\). Units in the other half of the complete block are their negatives. There are \(3^{t-1}\) units in a half block, so \(G(A_t)^2=1\); reduction mod 3 gives \(G(A_t)=(-1)^{t-1}\). In total \(U((j+w)!)/U(j!)=(-1)^i\) modulo \(3^t\).
- For N versus \(N-2w\) the low full block shifts are even. At the higher levels the two residues are \(3^t-3^s\) and \(3^t-3^{s+1}\), using the upper all-twos run and the lower all-zero run. Reflect the unit interval through \(3^t\); its even number of factors gives \(G(3^{s+1})/G(3^s)\) with no sign. These telescope to \(-1\).
- The arithmetic progression \(3-8e+6l\) covers the entire mod-\(3^t\) coset reducing to e once per \(3^{t-1}\) steps. A full coset product is \(\epsilon(e)\), since its principal-unit subgroup has odd order. The number of periods in w is odd. Also \(2^w=-1\) mod \(3^t\), since \(w\) is an odd multiple of \(3^{t-1}\). The last factor is therefore \(-\epsilon(e)\).

## What the root sees

In the reciprocal polynomial \(J_e\), a root \(\alpha\) belonging to this block has \(v_3(\alpha)=h/w\). Only the endpoint terms are minimal at that slope, since the reduced slope denominator is the whole width. Dividing by the endpoint monomials and reducing gives
\[
 \overline{\alpha^w/3^h}=-\overline{u_{j+w}/u_j}=(-1)^{i+1}\overline{e}.
\]
The uniformizer \(\pi=27/\alpha^2\) has valuation \(1/w\), but its residue \(\overline{\pi^w/3}=1\) loses the sign. This is marked endpoint information in the original reciprocal coordinate. The higher-precision unit ratio is a coefficient assertion, not a claim that the root ratio has that same higher congruence or that its field is a pure radical extension. This does not prove a new row exclusion for the Jacobian problem.

## Exact replay (JavaScript)

```js

const pow=(i)=>3n**BigInt(i);
const v3=n=>{let v=0n;for(;n>=3n;){n/=3n;v+=n;}return v;};
function unitEngine(t){
 const m=Number(pow(t)), mb=BigInt(m), half=(m-1)/2;
 const G=new Int32Array(m+1);G[0]=1;for(let i=1;i<=m;i++)G[i]=i%3?G[i-1]*i%m:G[i-1];
 function uf(n){let u=1;for(;n;n/=3n){
  const x=Number(n%mb), s=(n/mb)%2n?m-1:1;u=u*G[x]%m*s%m;
 }return u;}
 const inv=(a)=>{let z=1,b=a;for(let n=2*m/3-1;n;n>>=1){if(n&1)z=z*b%m;b=b*b%m;}return z;};
 function unit(n,j){const e=(n-1n)/3n, a=Number((3n-8n*e)%mb+mb)%m;
  const per=m/3, perB=BigInt(per);let d=1;
  for(let i=0;i<Number(j%perB);i++)d=d*((a+6*i)%m)%m;
  if((j/perB)%2n&&a%3===2)d=d*(m-1)%m;
  const z=Number(j%BigInt(2*per));let w=1;for(let i=0;i<z;i++)w=2*w%m;
  return uf(n)*inv(uf(n-2n*j))%m*inv(uf(j))%m*inv(w*d%m)%m;
 }
 return {m,unit,inv,G};
}
const eng=Array.from({length:6},(_,i)=>unitEngine(i+1));
let trials=0;
for(let d=2;d<=90;d+=3){
 if(d%9===8)continue;
 let r=0;while(pow(r)<BigInt(d))r++;
 const n0=pow(r+1)-BigInt(d);
 for(const k of [r+5,r+10,r+25,100]){
  const n=pow(k)-BigInt(d), e=(n-1n)/3n;
  for(const i of [r+1,r+2,r+4,r+5,k-1,k-3,Math.floor((k+r)/2)]){
   if(i<r+1||i>=k)continue;
   const w=pow(i), h=(3n*w-1n)/2n;
   let j0=0n, min=0n;
   for(let z=1n;z<=n0/2n;z++){
    const V=z+v3(n0)-v3(n0-2n*z)-v3(z), f=w*V-h*z;
    if(f<min){min=f;j0=z;}
   }
   const j=j0+(w-pow(r+1))/2n;
   if(j>=w||((n-2n*j)/w)%3n!==2n)throw Error("endpoint shape");
   for(let t=1;t<=6;t++)if(i>=r+t&&k-i>=t){
    const {m,unit,inv}=eng[t-1];
    const got=unit(n,j+w)*inv(unit(n,j))%m;
    const want=((i%2===0)===(e%3n===1n))?1:m-1;
    if(got!==want)throw Error("residue "+[d,k,i,t,got,want]);
    trials++;
   }
  }
 }
}
text({trials});

```
