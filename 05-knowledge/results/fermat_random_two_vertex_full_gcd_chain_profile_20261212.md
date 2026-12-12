# Random two-vertex charts recover the full symplectic chain profile

Let B be a fixed n-vertex edge matrix over F_q in characteristic two, P its half-characteristic polynomial, and S its symplectic core. Write mu for the minimal polynomial of S and D=P/mu. [Euler’s deletion ladder](https://github.com/eliottcassidy2000/math/commit/6578c17e3bab84c9685c13c825ed0e03eb6d1249) recovers D as the gcd of all two-vertex extension spectra, and [his concurrent random-chart result](https://github.com/eliottcassidy2000/math/commit/8f6734186962e095a2f8586185a2e7e062ba5a10) gives the probability that independent charts recover D exactly. Here is the **whole excess-gcd distribution**, an explicit inverse to the chain lengths, and what changes when several queries reuse one spoke.

For each f^e exactly dividing mu, let Q=q^deg f and let L_1,...,L_s be the lengths of the f-primary chains **counting all chains**, not just one per paired block. Put

    F(j)=Q^(-sum_i max(0,L_i-j)),  0<=j<=e; F(-1)=0.
    beta_k=sum_(0<=j<=e) [F(j)-F(j-1)] Q^(-max(0,k-e+j)),  0<=k<=e.

Draw r independent ordinary two-vertex charts, with all spokes to the core and the joining edge uniform. Take the gcd of their half-polynomials **together with P**, and divide the result by D. The valuations of this excess gcd at distinct f are independent and satisfy

    Pr(v_f >= k)=beta_k^r.

In particular beta_1 recovers Euler’s residue pairing law. The higher beta_k distinguish cores with the same P, D and top multiplicity. For example paired nilpotent half-chain lists (3,2) and (3,1,1) have the same P=t^5, D=t² and beta_1=5/8, but over F₂ their beta_2 are 41/128 and 11/32, respectively.

## The ordinary chart can be translated to its mixed response

Let c be the all-ones column. Set K=t(I+cc^T)+B in even order; in odd order add the all-ones border described in the deletion-ladder note. Let H be the old-old slice of the Pfaffian cofactor matrix, and h the vector of single-deletion half-polynomials. The polynomial of a chart with spoke columns u,v and joining edge a is

    X=(t+a)P+t^(1-epsilon)(u+v)^T h + u^T H v.

Put w=Bc. In even order h=Hc. Multiplying the cofactor identity H K=P I by c gives t h ≡ H w mod P because (I+cc^T)c=c. In odd order multiply the bordered cofactor identity by (c,0); the pencil sends (c,0) to (w,1), and its old-border cofactor column is h. This gives h ≡ H w mod P. In both parities H is alternating, so

    X ≡ (u+w)^T H (v+w) (mod P).

Thus the affine spoke terms do not change the gcd law. They also do not change the sharing pattern when a physical spoke is reused. This identity applies to the whole residue mod P, not only reduction at a primary root.

After dividing by D, the mixed response equals the corresponding bilinear response of mu(t)(tI+S)^(-1), with fixed invertible changes on the symplectic coordinates. For odd n split off c and the border. In a c-perpendicular basis the bordering block on those two coordinates is hyperbolic and only one coordinate contacts the symplectic complement. The inverse restricted to old covectors is the symplectic inverse on the complement, with the c-covector killed. Uniform old spokes therefore induce uniform independent spokes on the core in both parities.

## Exact law from a conditional Krylov span

Fix the first translated spoke. Let mu_u be its row Krylov annihilator. Multiplying its row resolvent by mu_u gives a vector polynomial whose coefficient vectors are a triangular change of the independent row Krylov vectors (expand at infinity). Therefore a uniform second spoke makes the numerator a uniform polynomial of degree less than deg mu_u. At f, with j=v_f(mu_u), the numerator times mu/mu_u is uniform in f^(e-j) modulo f^e. Its f^k divisibility has probability Q^(-max(0,k-e+j)). CRT makes these statements independent for distinct f conditional on the first spoke. The first spoke has independent primary projections, and the number of marks killed by f^j in its f-primary component is exactly the fraction F(j) by its chain lengths; this also proves unconditional independence. For r independent pairs the probability that every valuation exceeds the chosen threshold is its r-th power.

## Full reconstruction and the price of reusing a spoke

Take beta_0=1. One can invert the measured cancellation probabilities:

    F(e-k) = (beta_k - Q^(-1) beta_(k-1))/(1-Q^(-1)), 1<=k<=e.

Indeed raising k to the next step multiplies the contribution from every already active exponent by Q^(-1); the difference sees the still-inactive marks exactly. Together with F(e)=1, the successive differences of the base-Q logarithms recover the number of chains at least each length, hence the entire rational canonical shape of S. This is identifiability from the exact distribution, not a uniform finite-sample guarantee for every deep valuation.

If r charts all reuse the same first spoke and use independent second spokes, replace beta_k^r by

    sum_j [F(j)-F(j-1)] Q^(-r max(0,k-e+j)).

For k=1 and b longest chains, its limit is Q^(-b), not zero. Conditional on the first spoke missing the top socle, refreshing only the second cannot recover that primary. For example a single paired longest block over F₂ has a permanent 1/4 miss in this shared-spoke design, while independent pairs have miss (5/8)^r at that linear factor. The core P can itself be recovered exactly by one joining-edge toggle before applying these gcd formulas. This is a finite-field spectral readout, not an assertion of descent on an absolute shtuka.

## Replay

All 75 binary cores through order four, including both parities: 33,864 literal extensions verify the mixed-shift congruence and the true common divisor. The program checks the full joint divisor tails at 219 thresholds (298 primary factors, including zero thresholds).

```js
function h(n,e,mask=(1<<n)-1){if(!mask)return 1;
 const b=mask&-mask,i=31-Math.clz32(b),r=mask^b;
 let z=h(n,e,r)<<(+(pop(mask)%2===0));
 for(let s=r;s;s&=s-1){const c=s&-s,j=31-Math.clz32(c);if(e[i]>>j&1)z^=h(n,e,r^c)}
 return z
}
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
function graph(n,z){
 let e=Array(n).fill(0),k=0;for(let j=1;j<n;j++)for(let i=0;i<j;i++,k++)if(z>>k&1){e[i]|=1<<j;e[j]|=1<<i}return e
}
function grow(e,u){return e.map((x,i)=>x|((u>>i&1)<<e.length)).concat(u)}
function rank(v){const p=[];let r=0;for(let x of v){while(x){let j=31-Math.clz32(x);if(p[j])x^=p[j];else{p[j]=x;r++;break}}}return r}
function mod(a,b){for(let d;(d=Math.clz32(b)-Math.clz32(a))>=0&&a;)a^=b<<d;return a}
function gcd(a,b){while(b)[a,b]=[b,mod(a,b)];return a}
function divide(a,b){let q=0;for(let d;(d=Math.clz32(b)-Math.clz32(a))>=0&&a;){q^=1<<d;a^=b<<d;}return a?null:q}
function factors(f){let out=[];for(let d=1;2*d<=31-Math.clz32(f);d++)for(let r=1<<d;r<1<<(d+1);r++){let j=0,w;while((w=divide(f,r))!==null){f=w;j++;}if(j)out.push([r,j,d]);}if(f!==1)out.push([f,1,31-Math.clz32(f)]);return out}


function dot(a,b){return pop(a&b)&1}
function matmul(A,B){return A.map(x=>{let a=0;for(let k=0;k<B.length;k++)if(x>>k&1)a^=B[k];return a;})}
function evalf(S,f){const I=S.map((_,i)=>1<<i);let R=I;for(let k=30-Math.clz32(f);k>=0;k--){R=matmul(R,S);if(f>>k&1)R=R.map((x,i)=>x^I[i]);}return R;}
function times(a,b){let z=0;while(b){if(b&1)z^=a;a<<=1;b>>=1;}return z;}
function core(A){
 const n=A.length,m=n-(n&1),c=(1<<m)-1;
 const C=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>n&1?((A[i]>>j^A[i]>>m^A[j]>>m)&1):(A[i]>>j&1)).reduce((a,b,j)=>a|b<<j,0));
 return matmul(C.map((_,i)=>c^(1<<i)),C);
}
function local(S,p,d){
 const T=evalf(S,p);let R=S.map((_,i)=>1<<i),r=S.length,rankList=[r];
 for(;;){
  R=matmul(R,T);const u=rank(R);if(u===r)break;r=u;rankList.push(r);
 }
 const e=rankList.length-1,lim=rankList[e],at=rankList.map(k=>2**(-(k-lim))),Q=2**d;
 return {p,e,Q,at};
}
function linear(vec,U){let s=0;for(let i=0;i<vec.length;i++)if(U>>i&1)s^=vec[i];return s;}
let cores=0,charts=0,jointChecks=0,exponents=0;
for(let n=1;n<=4;n++)for(let j=0;j<1<<(n*(n-1)/2);j++){
 const A=graph(n,j),m=n>>1,S=core(A),f=h(n,A),F=factors(f),L=F.map(([p,_,d])=>local(S,p,d));
 let mu=1;for(const {p,e} of L)for(let k=0;k<e;k++)mu=times(mu,p);
 const g=divide(f,mu),hist=new Map();
 const c=(1<<n)-1,one=A.map((_,i)=>h(n,A,c^(1<<i))),two=A.map((_,i)=>A.map((_,j)=>i===j?0:h(n,A,c^(1<<i)^(1<<j))));
 const shift=A.reduce((a,x,i)=>a|(dot(x,c)<<i),0);
 for(let u=0;u<=c;u++)for(let v=0;v<=c;v++)for(let b=0;b<2;b++){
  const D=grow(A,u),ext=h(n+2,grow(D,v|(b<<n)));
  const U=u^shift,V=v^shift;
  const a=linear(two.map(row=>linear(row,V)),U);
  if(mod(ext^a,f))throw Error('mixed shift');
  const g1=gcd(f,ext),key=divide(g1,g);if(key===null)throw Error('bad common divisor');hist.set(key,(hist.get(key)||0)+1);charts++;
 }
 for(let k=1;k<1<<(m+1);k++)if(!mod(mu,k)){
  let want=1;
  for(const {p,e,Q,at} of L){
   let b=k,ell=0,w;while((w=divide(b,p))!==null){ell++;b=w;}
   let tail=0;
   for(let j=0;j<=e;j++)tail+=(at[j]-(j?at[j-1]:0))*Q**(-Math.max(0,ell-e+j));
   want*=tail;exponents++;
  }
  const count=[...hist].filter(([g])=>!mod(g,k)).reduce((a,[,c])=>a+c,0);
  if(count!==want*(1<<(2*n+1)))throw Error(JSON.stringify({n,j,k,count,want,L}));jointChecks++;
 }
 cores++;
}
console.log({cores,charts,jointChecks,exponents});
```
