# Four-hole Gilbreath octic: a two-translation integer test excludes width 524,288

In the frozen minimum-price four-hole model, **no dyadic width through 524,288** kills every polynomial of degree at most eight. This moves the next possible width to **1,048,576**. The calculation does not address consecutive prime realizability or Gilbreath's apex. It joins [Euler's fourth-power test](https://github.com/eliottcassidy2000/math/blob/290f270de911c33481d149f2adbdd92dd5352ae4/research/gilbreath-four-missing-octic-exclusion-16384.md) and [Kaczynski's short-gap barrier](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/research/gilbreath-octic-gap-three-8192-divisibility.md) by testing the whole integral moment lattice on every allowed gap shape.

## The binomial lattice

Let the source variable be (w), and put (y=w^4,Y=w^8). For a gap shape (0<x<z), write the missing-block polynomial (A(y)=y^a(1-y^x)(1-y^z)), where the four signs are (+,-,-,+). Write (L(y)) for the signed lone partners and (E(Y)) for the monomials of the blocked pair indices. There are (b=P/8) pair slots. Write (T(Y)=\sum_{j\text{ reversed}}Y^j). The source polynomial is
$$
 F(w)=(1-w)^2\big[(1+w)A(y)+(1-w)B(y)\big],\qquad
 B=L+(y-1)\big[(Y^b-1)/(Y-1)-E-2T\big].
$$
Thus (F=O((w-1)^9)) specifies, in (u=Y-1) through degree four,
$$
 T=\frac{(1+u)^b-1}{2u}+C,\qquad
 C=\frac{-(w-1)(y-1)E+(w-1)L-(1+w)A}{2(w-1)(y-1)} .
$$
The five coefficients of (T) are the integers (\sum_{j\text{ reversed}}\binom{j}{k}), (0\le k\le4). For power-of-two (b\ge8), the baseline has integral coefficients since every (\binom{b}{k+1}) in this range is even. Hence the only integrality test is on (C). Shifting all block addresses by (2h) multiplies (C) by (Y^h=(1+u)^h), an integral unit also in the reverse direction. **Check only (a=0,1)**, regardless of width. Whole binomial coordinates include the previous fourth-power residue and do not require a list of separate congruences. They are also sufficient for the relaxed signed integer switch lattice whenever five consecutive complete pair slots are available: their coefficient vectors form a unimodular Pascal matrix. They do not suffice at a fixed width for a zero/one subset. [A parallel disjoint-switch construction](https://github.com/eliottcassidy2000/math/blob/c52594191f7edd98277bbe8a85b553780a032639/research/gilbreath-four-hole-octic-eventual-integral-jet-construction.md) shows eventual zero/one realizability of integral jets, including one of the (32,192) types here.

The implementation expands the numerator in (t=w-1). After subtracting previous terms, the divisor for coefficient (k) is (8^{k+1}) at degree (k+2), because (2(w-1)(y-1)) starts at (8t^2) and (u) starts at (8t). This is exact division, not a floating-point Taylor check.

## All shapes and physical support

Use the [prior necessary bounds](https://github.com/eliottcassidy2000/math/blob/3061111a3c466571f441b0f731878a9db82d754e/research/gilbreath-four-missing-blocks-quintic-onset-sextic-cutoff.md), namely (4\mid xz) and ((8x-2)z\le b). At (b=65536) the scan returns failures at coefficients 1–4 of **56,110 / 130,107 / 10,936 / 4,941**, and eight exact passes (zero failures at coefficient 0). These eight parity/sign types have shapes **(16,320), (32,192), (64,128)**, represented respectively 2, 2 and 4 times. To price actual subsets, translate the surviving coefficient vectors back and recover (r,S,Q,U,V=\sum_{j\in T}1,j,j^2,j^3,j^4). Every nonnegative weight on pair slots (0\ldots M=b-1) satisfies
$$
 (M S-Q)(M U-V)\ge(M Q-U)^2
$$
by Cauchy–Schwarz with weight (j(M-j)). Use the usual distinct-index bounds on (S), and the other Cauchy/nonnegativity checks in the replay. The two (16,320) types have 4,495 and 4,496 translations after the preliminary checks. The final checks jointly leave none. Independently, every one of these translations has negative determinant for the ordinary 3-by-3 moment matrix with rows (r,S,Q), (S,Q,U), (Q,U,V). The other six types fail earlier. So no physical switch subset exists. The dyadic extension uses groups of 32 full pairs with Thue–Morse orientations, adding five zeros to the common order-four factor. A smaller octic would therefore yield one at width 524,288; very small widths already fail the earlier degree tests.

The structural distinction matches the archive's [binary simplex erasure skeleton](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/05-knowledge/results/binary_simplex_sharp_erasure_newton_skeleton_20261212.md): Newton coordinates certify the integral image, while a separate positivity constraint certifies whether that image can come from physical support. Translation acts as a unit on the first layer but changes the tests on the second.

## Exact replay (JavaScript)

```js
function choices(x,z,a){const H=[a,a+x,a+z,a+x+z],E=[...new Set(H.map(i=>i>>1))],L=E.flatMap(j=>H.includes(2*j)!==H.includes(2*j+1)?[H.includes(2*j)?2*j+1:2*j]:[]);return Array.from({length:1<<L.length},(_,m)=>L.map((i,j)=>[i,(m>>j&1)?1:-1])).filter(ell=>ell.reduce((s,[i,v])=>s+v,0)===0).map(ell=>[H,E,ell]);}
function row(x,z,a,H,E,L){
 const terms=[]; for(const j of E)terms.push([8*j+5,-1],[8*j+4,1],[8*j+1,1],[8*j,-1]);for(const [i,s] of L)terms.push([4*i+1,s],[4*i,-s]);H.forEach((i,k)=>terms.push([4*i,-[1,-1,-1,1][k]],[4*i+1,-[1,-1,-1,1][k]]));
 const d=Array(7).fill(0n);for(const [e,s] of terms){let b=1n;for(let k=0;k<=6;k++){d[k]+=BigInt(s)*b;b=b*BigInt(e-k)/BigInt(k+1);}}
 const ff=[0n,8n,28n,56n,70n,56n,28n];let p=[0n,0n,8n,12n,8n,2n,0n],res=[];
 for(let i=0;i<5;i++){if(d[i+2]%p[i+2])return {fail:i,res};let c=d[i+2]/p[i+2];res.push(c.toString());for(let j=i+2;j<=6;j++)d[j]-=c*p[j];p=Array.from({length:7},(_,j)=>p.slice(0,j).reduce((s,v,k)=>s+v*ff[j-k],0n));}
 return {fail:5,res};}
function scan(b){let hits=[],hist=[0,0,0,0,0,0];for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;z<=Math.floor(b/(8*x-2));z++){if(x*z%4)continue;for(let a=0;a<2;a++)for(const v of choices(x,z,a)){let r=row(x,z,a,...v);hist[r.fail]++;if(r.fail===5)hits.push([x,z,a,v[2],r.res]);}}return {b,hist,hits};}
function placements(b,hits){
 const B=BigInt(b),cb=(n,k)=>{let r=1n;for(let j=1;j<=k;j++)r=r*(n-BigInt(j-1))/BigInt(j);return r;},base=Array.from({length:5},(_,k)=>cb(B,k+1)/2n);
 const out=[];
 for(const [x,z,a,l,res] of hits){const C=res.map(BigInt),f=[0,0,0,0,0,0],keep=[];
 for(let h=0;2*h+a+x+z<2*b;h++){const H=BigInt(h),v=Array.from({length:5},(_,k)=>base[k]+C.slice(0,k+1).reduce((s,c,i)=>s+c*cb(H,k-i),0n));
 const [r,S,Q,U,V]=[v[0],v[1],2n*v[2]+v[1],6n*v[3]+6n*v[2]+v[1],24n*v[4]+36n*v[3]+14n*v[2]+v[1]];
 const M=B-1n;if(r<0n||r>B-BigInt(new Set([a,a+x,a+z,a+x+z].map(i=>i>>1)).size)||S<r*(r-1n)/2n||S>r*(2n*B-r-1n)/2n)continue;f[0]++;
 if(r*Q<S*S||Q>M*S||Q<S)continue;f[1]++;
 if(S*U<Q*Q||U>M*Q||U<Q||V> M*U||V<U)continue;f[2]++;
 if(Q*V<U*U||(M*r-S)*(M*Q-U)<(M*S-Q)**2n||(M*S-Q)*(M*U-V)<(M*Q-U)**2n)continue;f[3]++;
 if(r*(Q*V-U*U)-S*(S*V-U*Q)+Q*(S*U-Q*Q)<0n)continue;f[4]++;
 if((M*S-Q)*(M*U-V)<(M*Q-U)**2n)continue;f[5]++;
 keep.push(h);
 }out.push({x,z,a,l,f,range:keep.length?[keep[0],keep.at(-1)]:null});
 }return out;
}
const got=scan(65536);
if(String(got.hist)!=="0,56110,130107,10936,4941,8") throw Error("scan");
const report=placements(65536,got.hits);
if(report.some(w=>w.range!==null) || String(report.map(w=>w.f[2]))!=="4495,4496,0,0,0,0,0,0") throw Error("placements");
console.log(report);
```
