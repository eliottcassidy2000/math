# Staircase relations lower the recoloring obstruction degree

2026-12-10. Extend [Shannon's square-root color threshold](chan_pak_square_root_color_cycle_ledger_20261210.md) and [Gauss's sharper upper bound](https://github.com/eliottcassidy2000/math/commit/461390f023a89a4028d753ef6ffc69cb91231108). The formal ledger ring is Q[p_3,p_5,…], with weighted degree given by the cycle lengths. Under q colors substitute \(p_j=\sum_{i=1}^q x_i^j\).

**General relation.** In q colors there is a nonzero formal relation of weighted degree \(3(q+1)(q+2)/2\), improving the previous \((q+1)(2q+3)\) Hankel bound. Hence universal linear recovery on n-vertex ledgers requires at least \((\sqrt{2/3}+o(1))\sqrt n\) colors. The obstruction applies to mixtures of actual tournaments by Shannon's one-backward-arc triangular span theorem; it does not exhibit two individual indistinguishable boards.

**Small exact degrees.** The first relation degrees for q=1,2,3,4 are respectively **9,18,29,43**. The corresponding homogeneous kernel dimensions are **1,2,1,2**. The first two were already known; the last two strictly beat the general staircase certificate (30 and 45).

## Odd-only staircase construction

In the stable symmetric polynomial ring in variables y, let H_j be the complete homogeneous functions, with H_0=1 and H_j=0 for j<0. Their generating series is \(\exp(\sum_{\ell\ge1}p_\ell(y)z^\ell/\ell)\). Set r=q+1 and use the Jacobi–Trudi determinant
\[
       D_r(y)=\det(H_{r+1-2i+j})_{1\le i,j\le r}.
\]
It is the Schur function of staircase \((r,r-1,\ldots,1)\), hence vanishes on fewer than r variables. Equivalently the alternant on r variables has odd exponents \(2r-1,2r-3,\ldots,1\), so its value there is \(\prod_i y_i\prod_{i<j}(y_i+y_j)\); setting a variable to zero gives the smaller-variable vanishing and also confirms nonzeroness.

The determinant depends only on odd power sums. To see this without any character formulas, differentiate with respect to \(p_{2k}(y)\). The derivative of \(H_m\) is \(H_{m-2k}/(2k)\), so each summand of the derivative replaces one row i by row i+k, up to a scalar. This either duplicates a row or is entirely zero: if i+k>r the largest index at column r is ≤−1. Thus all derivatives with respect to even power sums vanish. Characteristic zero then gives the odd-only assertion.

Now substitute \(y_i=x_i^3\), i.e. replace every \(p_{\ell}(y)\) in that odd-only expression by \(p_{3\ell}(x)\). This is an injection of the formal odd power-sum polynomial ring into the ledger ring: the new indices are distinct and odd, and they all exceed or equal three. Consequently the formal relation stays nonzero, vanishes at q colors, and its weight triples the staircase size r(r+1)/2.

## Exact finite certificate

For each d expand every odd partition of d with parts ≥3 as a product of power sums. By symmetry retain one sorted exponent tuple per monomial orbit; this preserves the rational rank. The table gives column count and exact rank at first failure:

| q | d | columns | rank |
|---|---:|---:|---:|
|1|9|2|1|
|2|18|8|6|
|3|29|34|33|
|4|43|184|182|

The following Node-compatible replay checks all earlier degrees modulo the prime 10007 (full rank modulo one prime proves rational injectivity), and the boundary exactly over integers by cross-multiplication and row gcd reduction. Exponent packs and coefficients are represented as exact machine integers for this box: the base is at most 44, there are at most four coordinates, and a coefficient is bounded by \(4^{\lfloor43/3\rfloor}\). No floating-point rank, CRT guess or numerical tolerance is used.

~~~javascript

function parts(n,min=3){if(n===0)return [[]];let a=[];for(let j=min;j<=n;j+=2)for(const x of parts(n-j,j))a.push([j,...x]);return a;}
function mat(n,q){const B=n+1,W=Array.from({length:q},(_,i)=>B**i);
return parts(n).map(P=>{let m=new Map([[0,1]]);for(const a of P){const t=new Map;for(const [i,c] of m)for(const d of W){let j=i+a*d;t.set(j,(t.get(j)??0)+c)}m=t}return new Map([...m].filter(([k])=>{let x=k,prev=n+1;for(let j=0;j<q;j++){let l=x%B;if(l>prev)return false;prev=l;x=Math.floor(x/B)}return true}));});}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){const t=a%b;a=b;b=t}return a}
function exact(M){const piv=new Map;
for(const original of M){let h=new Map([...original].map(([k,v])=>[k,BigInt(v)]));while(h.size){let k=Math.max(...h.keys());const x=h.get(k),v=piv.get(k);
if(!v){piv.set(k,h);break;}const y=v.get(k),d=gcd(x,y),a=y/d,b=x/d;
if(a!==1n)for(const [i,z] of h)h.set(i,z*a);
for(const [i,z] of v){const t=(h.get(i)??0n)-z*b;if(t)h.set(i,t);else h.delete(i)}
let factor=0n;for(const z of h.values()){factor=gcd(factor,z);if(factor===1n)break;}
if(factor>1n)for(const [i,z] of h)h.set(i,z/factor);
}}return piv.size;}

function modular(M,p){const inv=Array(p).fill(0);inv[1]=1;for(let a=2;a<p;a++)inv[a]=(p-Math.floor(p/a)*inv[p%a]%p)%p;const piv=new Map;
for(const original of M){let h=new Map([...original].map(([k,v])=>[k,v%p]).filter(x=>x[1]));while(h.size){let k=Math.max(...h.keys());const x=h.get(k),v=piv.get(k);
if(!v){const u=inv[x];for(const [i,z] of h)h.set(i,z*u%p);piv.set(k,h);break;}
for(const [i,z] of v){const t=((h.get(i)??0)+p-x*z%p)%p;if(t)h.set(i,t);else h.delete(i)}
}}return piv.size;}

for(const [q,d,cols,r] of [[1,9,2,1],[2,18,8,6],[3,29,34,33],[4,43,184,182]]){
  for(let n=0;n<d;n++){
    const A=mat(n,q);
    if(modular(A,10007)!==A.length)throw Error("premature relation "+[q,n]);
  }
  const A=mat(d,q);
  if(A.length!==cols||exact(A)!==r)throw Error("boundary "+[q,d]);
}
~~~
