# In every genus, the first g odd Paley reads recover the Frobenius polynomial
December 12, 2026. [Riemann's quintic result](riemann_paley_degree3_to5_two_odd_trace_reads_genus2_20261212.md) recovers the genus-two polynomial from the first and third power traces. The same is true in arbitrary genus for a monic irreducible hyperelliptic equation of odd degree: **the g traces at depths 1,3,…,2g−1 determine the entire degree-2g polynomial**. Two ingredients make the bound g rather than 2g: reciprocity supplies the upper half of a polynomial identity, and Frobenius on the 2-torsion rules out common opposite roots. The marked tournament construction needs a parity read rather than unanimous sources/sinks when the base change splits the root orbit.

## Read an odd trace from marked arcs

Let f∈F_q[X] be irreducible of odd degree d=2g+1 with g≥1 and q≡3 mod 4. At odd depth m, put the d roots and the marks t∈F_(q^m) in the Paley tournament of order q^l, l=lcm(d,m) (odd). For a mark t outside the roots, multiply the d signs of its directed arcs to the roots, with + for out and − for in. Give a coincident mark value zero. The product equals χ_(q^l)(−f(t))=−χ_(q^m)(f(t)), because l/m is odd and −1 is nonsquare. Summing gives t_m=q^m+1−#C(F_(q^m)) for C:y²=f(x), with its one point at infinity. This recovers the source-minus-sink read when the d roots form a single Frobenius orbit over the mark field. For general m it keeps the product even if individual signs disagree. Thus the recipe also handles composite d and depths with gcd(m,d)>1.

## Why g odd traces suffice

Set L(T)=∏(1−α_iT), where the α_i are the Frobenius eigenvalues. The [hyperelliptic two-torsion description](https://m.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=8773&wshow=paper) represents J[2] by the even subsets of the d finite branch roots. Frobenius cycles these d roots, so its characteristic polynomial on the even subspace is (X^d−1)/(X−1) over F₂. Indeed the all-ones vector has odd coordinate sum and splits off the complementary fixed line. The displayed polynomial is squarefree because d is odd. The integer Frobenius characteristic polynomial thus has squarefree reduction mod 2. Its algebraic-integer roots cannot include α and −α: they would have identical reduction at a prime above 2. It follows that L(T) and L(−T) are coprime over Q.

The odd traces through 2g−1 give the ratio

    log(L(T)/L(−T)) = −2 Σ_{m odd} t_m T^m/m   modulo T^{2g}.

Suppose M is another such reciprocal polynomial for the same q and gives the same reads. Then E(T)=L(T)M(−T)−L(−T)M(T) has all coefficients below degree 2g zero. It is odd, so its degree-2g coefficient also vanishes. Moreover symplectic reciprocity implies

    E(T)=q^{2g} T^{4g} E(1/(qT)),

since the degrees of L and M are even. Hence all upper coefficients vanish as well. The ratios are genuinely equal, so their coprime numerator/denominator with constant term 1 give L=M. For reconstruction, compute the ratio series through degree 2g−1, then solve L(T)=R(T)L(−T) to that order with the reciprocal coefficients substituted. Uniqueness of a reciprocal polynomial solution of degree 2g follows from the same argument (using coprimality of the actual L). Without squarefree mod-2 reduction, a common even factor can be invisible to all odd traces.

## Checks over F₃

The genus-two example gives the known odd pair (−3,9). The next two examples, written from low coefficients upward, are:

| Equation f(x) | Odd traces | L coefficients |
| --- | --- | --- |
| x⁷+x²+2 | 1,1,1 | 1,−1,3,−3,9,−9,27 |
| x⁹+2x³+x²+1 | 1,1,−29,85 | 1,−1,3,−3,15,−9,27,−27,81 |

The replay counts marked products directly on the relevant finite fields and solves the odd-trace linear system modulo 1,000,003. It checks the result against ordinary Newton identities using the even point-count traces too. This arithmetic reconstruction reads the local Frobenius polynomial, not a Hodge line, an integral generator, or an absolute shtuka.

```js
const pc3=x=>(x%3+3)%3, vec=(x,n)=>Array.from({length:n},(_,i)=>Math.floor(x/3**i)%3);
function pmul(A,B){
 const C=Array(A.length+B.length-1).fill(0);A.forEach((a,i)=>B.forEach((b,j)=>C[i+j]+=a*b));return C.map(pc3);
}
function rem(a,b){
 const r=a.slice(),n=b.length-1;
 for(let i=r.length-1;i>=n;i--){const v=r[i];if(v)for(let j=0;j<=n;j++)r[i-n+j]=pc3(r[i-n+j]-v*b[j]);}
 return r.slice(0,n);
}
function irreducible(n){
 const F=[];for(let d=1;2*d<=n;d++)for(let z=0;z<3**d;z++)F.push([...vec(z,d),1]);
 for(let x=1;x<3**n;x++){const f=[...vec(x,n),1];if(F.every(g=>rem(f,g).some(Boolean)))return f;}
 throw Error('none');
}
function traces(f,m){
 const h=irreducible(m),q=3**m;
 const enc=v=>v.reduce((s,x,i)=>s+x*3**i,0);
 const add=(x,a)=>x-x%3+pc3(x%3+a);
 const mul=(x,y)=>enc(rem(pmul(vec(x,m),vec(y,m)),h));
 const sq=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
 let t=0,zeros=0;
 for(let x=0;x<q;x++){
  let y=0;for(let i=f.length-1;i>=0;i--)y=add(mul(y,x),f[i]);
  if(y)t+=sq.has(y)?-1:1;else zeros++;
 }
 return [t,zeros];
}
const mmod=x=>(x%1000003+1000003)%1000003;
const pow=(x,k)=>{let r=1;for(;k;k>>=1,x=mmod(x*x))if(k&1)r=mmod(r*x);return r;};
function solve(A,n){
 let p=0;
 for(let j=0;j<n;j++){
  const i=A.findIndex((r,k)=>k>=p&&r[j]!==0);
  if(i<0)continue;[A[i],A[p]]=[A[p],A[i]];
  const s=pow(A[p][j],1000001);A[p]=A[p].map(x=>mmod(x*s));
  for(let t=0;t<A.length;t++)if(t!==p){const r=A[t][j];A[t]=A[t].map((x,k)=>mmod(x-r*A[p][k]));}
  p++;
 }
 if(p!==n||A.slice(n).some(r=>r[n]))throw Error('not unique');
 return A.slice(0,n).map(r=>r[n]);
}
const out=[];
for(const g of [2,3,4]){
 const f=irreducible(2*g+1), t=[null];for(let j=1;j<2*g;j++)t.push(traces(f,j));
 const L=[1];for(let i=1;i<=g;i++){
  let x=0;for(let k=1;k<=i;k++)x-=t[k][0]*L[i-k];
  if(x%i)throw Error('Newton');L.push(x/i);
 }
 const R=[1n];
 for(let i=1;i<2*g;i++){
  let s=0n;for(let k=1;k<=i;k+=2)s-=2n*BigInt(t[k][0])*R[i-k];
  if(s%BigInt(i))throw Error('series');R.push(s/BigInt(i));
 }
 function basis(j,k){return k===j?1:k===2*g-j?3**(g-j):0;}
 const A=Array.from({length:2*g-1},(_,i)=>Array.from({length:g+1},(_,h)=>{
  const j=(h+1)%(g+1),r=i+1;
  let a=BigInt(basis(j,r));for(let k=0;k<=r;k++)a-=R[r-k]*BigInt((-1)**k*basis(j,k));
  return mmod(Number((j===0?-a:a)%1000003n));
 }));
 const ans=solve(A,g);if(String(ans)!==String(L.slice(1).map(mmod)))throw Error([g,ans,L]);
 out.push({g,f,odd:t.slice(1).filter((_,i)=>i%2===0).map(x=>x[0]),L:L.concat(L.slice(0,g).reverse().map((x,i)=>x*3**(i+1)))});
}
console.log(out);
```
