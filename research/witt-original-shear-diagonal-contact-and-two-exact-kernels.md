# Third-sector Witt gluing is a diagonal contact, not a tensor factor

At depth three in the original Lean local tests, [Heraclitus](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md), [Shannon](https://github.com/eliottcassidy2000/abstract-structures/blob/bb9542ae2997fae06a901de354ef74cf8ac49867/abstract-concepts/original-witt-depth-three-all-exponents-prime-power-clock.md), and [Hadamard](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2f0af43c1b3c76307462d283fa78886ec05f5725/sources/witt-original-depth-three-two-sector-hermite-count.md) identify a common register Z = U₀^(p²)U₂/U₁^(2p) for the two separate-slot sectors. The third sector has a different kind of contact. Here is its exact test on each old tensor block, followed by two full cross-block kernels for the actual Lean profile. These are source-local results, not an absolute-shtuka construction.

## A diagonal factor with raw cost e

Use the sign in the [original matrices M34780:14–37](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37): the third adapted slot is U=X−Y and V=Y, so original X=U+V, Y=V (Witt operations). In the adapted variables U the leading raw t-orders for e≥3 obey

    w(U₀)=e,    w(U₁)≥(e−1)p>e,    w(U₂)≥(e−2)p²>e.

The inequalities also hold for p-divisible e by Shannon's valuations. All V coordinates have independent generic constant terms. The derivatives of Witt translation in the U₀ direction at U=0 are

    ∂X₀/∂U₀=1,
    ∂X₁/∂U₀=−V₀^(p−1),
    ∂X₂/∂U₀=V₁^(p−1)V₀^(p−1)−V₀^(p²−1).

To derive these, first differentiate the equality of [Witt ghost polynomials](https://math.mit.edu/~larsh/papers/s03/wittsurvey.pdf) over the integral polynomial ring, divide the last two equalities by p and p² respectively, and only then reduce mod p. No division by p in the coefficient field is used. The third derivative is a nonzero polynomial. The numerator and denominator powers X₀^(p²) and X₁^(2p) have zero formal derivative in characteristic p. Thus the only first-order term in Z_X−Z_Y is the X₂ derivative times V₀^(p²)/V₁^(2p), contributing raw order **exactly e**. Terms involving U₁, U₂ or two U factors have strictly larger order. This is a different scale from the p² orders bought by each marked root in a collapsing slot.

Take any original two-slot chain pair and write its elements as M_X M_Y F(Z_X,Z_Y) in the common Laurent notation, with monomial prefactors and degree ceilings D_X,D_Y. The prefactors are t-adic units in the shear sector, since X,Y have generic constant terms. For H=(Z_X−Z_Y)^j, F/H not divisible by Z_X−Z_Y has nonzero restriction to the diagonal. As Z_Y has transcendental residue, w(F)=e j. The same argument works for every e≥3, so arbitrary cutoffs G_e=p²g_e contribute just the single divisor (Z_X−Z_Y)^J with J=max_{e≥3}(0,ceil(G_e/e)).

At e=2, U₀=U₁=0 in the special fiber and U₂ has a nonconstant independent residue. Hence X and Y reduce to (V₀,V₁,V₂+U₂) and (V₀,V₁,V₂). The two Z values are algebraically independent, and w(F)=0 for every nonzero F from this one block. At e=1 the same conclusion holds: U₀ reduces to zero, and the residue of U₂ is affine in an independent fresh variable with nonzero coefficient even after fixing U₁. Consequently *either* positive cutoff at e=1 or e=2 kills every isolated original tensor block. This does not kill sums across the blocks. A simple real witness for why the distinction matters is X₀^aY₀^a(X₀−Y₀)^a: it has raw order ea in each of the three sectors and fits separate caps 2a, but its monomials occupy different original blocks.

Combining with the two-slot product from the previous notes: keep any reduced degree ceilings D_X,D_Y and the root polynomials H_X,H_Y (reject a failed whole-chain gate first). If e=1,2 have no positive shear cutoff, the exact **isolated block** dimension for all three sectors is

    [D_X+1−deg H_X−J]_+ [D_Y+1−deg H_Y−J]_+.

Indeed H_X(Z_X), H_Y(Z_Y) and Z_X−Z_Y are pairwise coprime as divisors; even common scalar roots do not make the divisors the same. Multiplication by their product shifts both separate degrees by its respective degree. For a positive low-exponent shear gate the isolated-block dimension is zero.

## A first exact merger of blocks at e=2

The actual order-zero specialization for e=2 is X₀=Y₀, X₁=Y₁, with X₂,Y₂ free and independent. The corresponding shear kernel is the ordinary ideal (X₀−Y₀,X₁−Y₁) before the higher order requirements are imposed. If original chain keys are k=b+2pd and l=a+pb+p²d for a term X₀^a X₁^b X₂^d, the specialization keeps **k_X+k_Y, l_X+l_Y, d_X,d_Y**. Those four numbers uniquely determine the image monomial. Hence the exact first-rung kernel across chains is obtained by summing the tensor-chain coefficient rows in blocks grouped only by the two *sums* of keys. This merges blocks but preserves all third-coordinate exponents. For p=5, r=3 and Ts=0, Tℓ=7, the two-sector dimension is 5,125,696. The first-rung third-sector map has rank 39,153 across 5,535 merged-key groups. This leaves 5,086,543 directions before the higher-order shear gates. The finite modular replay is given below; the large first-rung kernel is not an actual full three-sector count at this parameter.

## Exact complete intersections for Tℓ=1,2, Ts=0

In [M01690:15–37](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M01690.lean#L15-L37), take p=5, m=2, r=3, Ts=0, Tℓ=z. Original slot ceilings are D=25z in integral weights (1,5,25). The e=1 gate is automatic; e=2,3 have raw bounds 25z,50z. In any adapted chart, below raw order 2(e−1)p² the uncorrected monomial terms cannot cancel. By the shared chain normal form, a leading collision needs two distinct monomials on the same chain. A chain with two terms contains at least one A or B and its common raw order is ≥2(e−1)p² since its monomial prefactor has nonnegative order. For z=1,2 the cutoffs are at or below this first collision order. Therefore one must delete precisely the coefficients of U-monomials with weight smaller than the corresponding cut, with no approximation.

| z | Slot cap | One separate-slot dimension | Two-sector dimension | Rank adding only shear e=2 | Rank adding only shear e=3 | Full three-sector dimension |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 25 | 29 | 841 | 841 | 841 | 0 |
| 2 | 50 | 100 | 10,000 | 10,000 | 10,000 | 0 |

The ranks are exact over F₅ and thus over any extension. The code expands the Witt addition polynomials from the integral ghost equalities, truncates only in the nonnegative U-orders, and eliminates over F₅ separately by total Witt degree. The first two conditions are already enforced by the one-slot list, and restricting either third-sector exponent gives full column rank. No Lean replay is claimed. The next threshold z=3 crosses the first local collision, so a full calculation must retain the raised-order coordinate *after* the shear. This is distinct from [Gauss's sharp low-cut separate-slot law](https://github.com/eliottcassidy2000/math/blob/9d67a2e74ee0063d8e4d3fa21a5e12f7f9a19515/research/witt-depth-three-three-sector-low-cut-hilbert-series.md) and [Lagrange's exact high window](https://github.com/eliottcassidy2000/math/blob/885588c11ce084a8fe5112e1aaef24033b51e584/research/witt-depth-three-sector-intersection-exact-high-window.md). Only the indicated two source parameter choices are settled here.

### Replays (JavaScript)

Full three-sector rank:
```js

const B=256, u=[1,B,B**2],v=[B**3,B**4,B**5],P=5,P2=25;
const mod=x=>(x%5+5)%5, M=(k,c=1)=>new Map([[k,c]]);
function add(a,b,f=1){for(let [k,c] of b){const val=(a.get(k)||0)+f*c;if(val)a.set(k,val);else a.delete(k);}return a}
function mul(a,b,small=false){let c=new Map;for(let [i,x] of a)for(let [j,y] of b){let k=i+j;let s=(c.get(k)||0)+x*y;if(small)s=mod(s);if(s)c.set(k,s);else c.delete(k)}return c}
function pow(a,n,small=false){let x=M(0);for(let j=0;j<n;j++)x=mul(x,a,small);return x}
function div(a,d,small=false){for(let [k,x] of a){if(x%d)throw Error('not integral');let y=x/d;if(small)y=mod(y);if(y)a.set(k,y);else a.delete(k)}return a}
const x0=add(M(u[0]),M(v[0]));
const x1=add(add(M(u[1]),M(v[1])),div(add(add(M(P*u[0]),M(P*v[0])),pow(x0,P),-1),P));
const x2=add(add(M(u[2]),M(v[2])),div(add(add(add(add(add(M(P2*u[0]),M(P2*v[0])),M(P*u[1],P)),M(P*v[1],P)),pow(x0,P2),-1),pow(x1,P),-P),P2,true));
const Uweights=k=>{let a=k%B,b=Math.floor(k/B)%B,d=Math.floor(k/B**2)%B;return [2*a+5*b,3*a+10*b+25*d]};
function run(z,mode=0){
 const G=[25*z,50*z],good=k=>{let w=Uweights(k);return (mode!==3&&w[0]<Math.min(G[0],50))||(mode!==2&&w[1]<Math.min(G[1],100))};
 const Small=a=>new Map([...a].filter(([k])=>good(k)));
 const C=[x0,x1,x2].map((a,j)=>{let arr=[M(0)];for(let i=1;i<=25*z/5**j;i++)arr.push(Small(mul(arr[i-1],a,true)));return arr;});
 const S=[];
 for(let a=0;a<=25*z;a++)for(let b=0;b<10&&a+5*b<=25*z;b++)for(let d=0;(d===0||a<25)&&a+5*b+25*d<=25*z;d++)for(let n=0;a+5*b+25*d+50*n<=25*z;n++){
  let H=[1],h=[];
  for(let e=2;e<=3;e++){let h0=Math.max(0,Math.ceil((G[e-2]-(e*a+(e-1)*5*b+(e-2)*25*d+50*n*(e-1)))/25));for(let i=0;i<h0;i++){let h1=Array(H.length+1).fill(0);for(let j=0;j<H.length;j++) {h1[j]=mod(h1[j]+H[j]*(e===2?1:3));h1[j+1]=mod(h1[j+1]+H[j]);}H=h1;}}
  for(let j=0;j+H.length-1<=n;j++){
    const X=new Map,Y=new Map,dg=a+5*b+25*d+50*n;
    for(let i=0;i<H.length;i++)if(H[i]){let k=i+j,A=a+25*k,L=b+10*(n-k),D=d+k;
       add(X,Small(mul(Small(mul(C[0][A],C[1][L],true)),C[2][D],true)),H[i]);
       Y.set(A*v[0]+L*v[1]+D*v[2],H[i]);
    }
    for(let [k,c] of X){let h=mod(c);if(h)X.set(k,h);else X.delete(k)}
    S.push({X,Y,dg});
  }
 }
 let groups=new Map,R=0;
 for(let a of S)for(let b of S){let d=a.dg+b.dg,piv=groups.get(d);if(!piv){piv=new Map;groups.set(d,piv)}let A=mul(a.X,b.Y,true);while(A.size){let k=Infinity;for(let j of A.keys())if(j<k)k=j;let a=A.get(k),P=piv.get(k);if(!P){let m=[0,1,3,2,4][a];for(let [j,c] of A)A.set(j,mod(c*m));piv.set(k,A);R++;break;}for(let [j,c] of P){let x=mod((A.get(j)||0)-a*c);if(x)A.set(j,x);else A.delete(j);}}}
 return [z,S.length,S.length**2,R,S.length**2-R];
}

const expected=[[1,29,841,841,0],[2,100,10000,10000,0]];
for(const want of expected)for(const mode of [2,3,0]){
 const got=run(want[0],mode);
 if(String(got)!==String(want))throw Error(JSON.stringify({mode,got,want}));
 console.log({mode,got});
}

```

First-rung specialization rank at the larger parameter:
```js
const p=5;
function mul(a,b){let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=(c[i+j]+a[i]*b[j])%p;return c;}
function rank(z){
 let c=p*p*z,S=[];
 for(let a=0;a<=c;a++)for(let b=0;b<2*p&&a+p*b<=c;b++)for(let d=0;(d===0||a<p*p)&&a+p*b+p*p*d<=c;d++)for(let n=0;a+p*b+p*p*d+2*p*p*n<=c;n++){
 let H=[1],v=[];
 for(let e=2;e<=3;e++){
 let h=Math.max(0,Math.ceil((p*p*(e-1)*z-(e*a+(e-1)*p*b+(e-2)*p*p*d+2*n*(e-1)*p*p))/(p*p)));
 v.push(h);for(let i=0;i<h;i++)H=mul(H,[e===2?1:3,1]); // c2=4,c3=2
 }
 for(let j=0;j+H.length-1<=n;j++)S.push({d:d+j, k:b+2*p*(d+n), l:a+p*b+p*p*d+2*p*p*n, H});
 }
 const groups=new Map(),side=z+1,len=side*side, inv=[0,1,3,2,4];let R=0;
 for(let a of S)for(let b of S){
   let k=(a.k+b.k)*(2*c+1)+a.l+b.l;
   let pivot=groups.get(k);if(!pivot){pivot=[];groups.set(k,pivot);}
   let v=new Uint8Array(len);
   for(let i=0;i<a.H.length;i++)for(let j=0;j<b.H.length;j++)v[(a.d+i)*side+b.d+j]=a.H[i]*b.H[j]%p;
   for(let k=0;k<len;k++)if(v[k]){if(!pivot[k]){let f=inv[v[k]];for(let j=k;j<len;j++)v[j]=v[j]*f%p;pivot[k]=v;R++;break;}
    let f=v[k],w=pivot[k];for(let j=k;j<len;j++)v[j]=(v[j]+(p-f)*w[j])%p;
   }
 }
 return [z,S.length,S.length**2,groups.size,R,S.length**2-R];
}

if(String(rank(7))!=="7,2264,5125696,5535,39153,5086543") throw Error("first-rung mismatch");
```
