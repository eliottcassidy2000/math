# Unequal one-sided Witt cuts: an exact parity surcharge

In the depth-three exponent-two source over characteristic p odd (e=2<p), prescribe nonnegative integer raw cuts q_X and q_U on X and U=X−Y. The degree cap M is imposed on X only; Y is unrestricted. Any additional finite Y-cut is permitted and does not change the minimum.

Define the effective cut q* by rounding q up to the next even integer only when q is odd and q<p. Then the exact minimum is
```
M_min = ceil((q_X* + q_U*)/2).
```
Equivalently, add one to the ordinary half-sum bound exactly when both original cuts are odd and at least one is below p. For example, at p=5, cuts (3,75) need cap 40 rather than 39, while (5,75) fits cap 40 without any surcharge. This extends the [conic proof and equal-cut attainment](https://github.com/eliottcassidy2000/math/blob/e9cf39880cb1a03c254994ea56dba659437f57f0/research/witt-exponent-two-one-sided-all-cuts-conic-proof.md) to the uneven case, including a binding low cut opposite an arbitrarily large one.

## Full-source lower bound: a local parity restriction on the conic

Use the same injective specialization on z²=x(x−y) as in the cited proof, with x,y the two heads and t,s the tested first-tail and head in the relevant branch. The involution z↦−z fixes x and the spectator field, including the auxiliary coefficients α,β. At each of the two marked branches all substituted source coordinates are **even modulo z^p**. Here is the only point needing a further check beyond the earlier construction.

- The first tail has the form a(z²)+α z^p with a(z²)=O(z^(p+1)), both for X and the tested tail in U. This follows from the two Hermite congruences on the polynomial f(x) used to interpolate the first carry.
- The prescribed local target for the top digit contains t^(2p)/(4s^(p²)), with s even and of order two. In characteristic p the only odd term in t^(2p) is 2a(z²)^p α^p z^(p²). Its order after division by s^(p²) is at least p(p+1)+p²−2p²=p. The other part of the second target is the genuine second Witt carry and Y₂. It is polynomial in regular local arguments, whose odd parts already have order at least p, so its odd part also has order at least p.
- The top interpolation matches these targets modulo z^(p²). The independent term β z^(p²) cannot affect odd orders below p.

Consequently the image of every source polynomial is even modulo z^p at the two branches. It already vanishes to order at least the raw cut at each branch, by the normal-form estimates of the conic specialization. If the stipulated cut is odd and below p, its leading possible order is therefore at least the next even integer. Count the two *rounded* zero orders against the two poles, each of order at most M. Since the specialization is injective, the resulting lower bound is M≥ceil((q_X*+q_U*)/2). The genuine second carry was included in the construction; no head-only approximation to the full test is used.

## A basis for the entire one-tail slice, and attainment

Work first over the rational function field in the spectator digits. Let J=X₁, and choose f(x) of degree ≤p as in the conic proof. Thus f is zero modulo x^((p+1)/2), and f(x)−Y₁−C₁(x−y,y) is zero modulo (x−y)^((p+1)/2). Write Z=J−f(x). This is a polynomial coordinate change preserving X-slot cap in both directions, since J has weight p. It is **not** claimed to preserve a separate bound in Y.

At either branch Z has the same leading symbol, and order p, as its tested first tail. In particular, in the one-tail slice a sum of terms a_k(x) Z^k passes the two cuts iff each coefficient a_k is divisible by the two powers of x and x−y prescribed below. For each branch, the head and first-tail leading symbols are algebraically independent over the spectator field (also directly from the generic leading terms in the [pinned depth-three normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md)). Different powers of Z cannot cancel at a tied raw order.

Set A(k)=max(0,ceil((q_X−pk)/2)) and B(k)=max(0,ceil((q_U−pk)/2)). A basis of the simultaneous one-tail space at cap M is
```
x^(A(k)+i) (x−y)^B(k) Z^k
for k≥0 and 0≤i≤M−pk−A(k)−B(k).
```
Its dimension is the sum over k of the positive part of M−pk−A(k)−B(k)+1. This is the dimension over the spectator field, or after localizing the Y-polynomial carrier. If one also wants a finite Y-cut over the polynomial ring, clear denominators and multiply by enough Y-head powers; that leaves the X cap and the other two orders unchanged.

The head-only vector k=0 attains the formula for the full-source minimum except when both cuts are odd and both are at least p. In that last case k=1 gives the exact lower bound. For example at p=5 and M=40 the one-tail dimensions are two for cuts (3,75) and one for (5,75); in both examples M=39 gives zero. For common order 75 and cap 75, there are eight one-tail directions over the unrestricted spectator field: k=1,3,…,15. This is not the same as the much smaller dimension with a simultaneous finite Y cap.

## Independent checks in small prime fields

The replay computes the rank before any first-tail coordinate change, using the actual first Witt carry. It specializes y=1,Y₁=2, valid for the one-tail rank since the interpolation and basis proof work over any spectator field with y≠0. It checks 29,744 parameter choices over p=3,5,7,11. The checks validate the rank formula in this slice, while the exclusion of *all* higher-tail solutions below the predicted minimum is the conic parity argument.

~~~js
const mod=(x,p)=>(x%p+p)%p,B=256,enc=(i,j)=>i+B*j;
const mon=(k,v=1)=>new Map([[k,v]]);
const add=(m,k,c,p)=>{const z=mod((m.get(k)||0)+c,p);if(z)m.set(k,z);else m.delete(k);};
const mul=(a,b,p)=>{const o=new Map;for(const [k,c]of a)for(const [l,d]of b)add(o,k+l,c*d,p);return o;};
function checks(p){
 const top=2*p+3,M=2*p+5;
 const x=new Map([[1,1],[0,1]]),J=new Map([[B,1],[0,2%p]]);let bin=1;
 for(let i=1;i<p;i++){bin=bin*(p+1-i)/i;add(J,i,-bin/p,p);}
 const pow=(f,n)=>{const a=[mon(0)];for(let i=1;i<=n;i++)a.push(mul(a[i-1],f,p));return a};
 const X=pow(x,M),Y=pow(J,Math.floor(M/p)), R=[];
 for(let i=0;i<=M;i++)for(let j=0;i+j*p<=M;j++)R.push([i,j,mul(X[i],Y[j],p)]);
 let n=0;
 for(let a=0;a<=top;a++)for(let b=0;b<=top;b++)for(let m=0;m<=M;m++){
  let col=0;const piv=new Map;
  for(const[i,j,r]of R){if(i+j*p>m||2*i+p*j<a)continue;col++;
   const v=new Map([...r].filter(([k])=>2*(k%B)+p*Math.floor(k/B)<b));
   while(v.size){const i=Math.min(...v.keys()),d=v.get(i),w=piv.get(i);
    if(!w){let f=1;while(f*d%p!==1)f++;
      for(const[k,c]of v)v.set(k,c*f%p);piv.set(i,v);break;}
    for(const[k,c]of w)add(v,k,-d*c,p);}
  }
 const q=(t,j)=>Math.max(0,Math.ceil((t-p*j)/2));
 let expected=0;for(let j=0;j*p<=m;j++)expected+=Math.max(0,m-p*j-q(a,j)-q(b,j)+1);
 const sharp=Math.ceil((a+b)/2)+(a%2===1&&b%2===1&&Math.min(a,b)<p?1:0);
 if(col-piv.size!==expected||Boolean(expected)!==(m>=sharp))throw Error([p,a,b,m,col-piv.size,expected,sharp]);
 n++;
 }
 return n;
}
const n=[3,5,7,11].map(checks);
if(String(n)!=="1200,3136,6480,18928")throw Error("count");console.log(JSON.stringify(n));
~~~

## Archive crosswalk

- The [coherence versus cost card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) distinguishes satisfying the separate projections from finding one object satisfying their common bound. Here the one-point degree estimates miss a parity condition on the same image.
- [March metagraph topology census](https://github.com/eliottcassidy2000/math/blob/9155ac5101d36aab20e25db50db16a9e8717fc0c/05-knowledge/results/wiggly_topology_s285.out) records loops that do and do not survive filling. It suggests keeping a branch-wise local obstruction distinct from the total pole budget; graph filling is not itself part of the proof.
- [July blue reflection parity](https://github.com/eliottcassidy2000/math/blob/569c4e77cde10ef8130bf289a682648efb6edf15/01-canon/theorems/THM-790-blue-parity-law-proved.md) makes the involution visible before reducing the parity law. Here the branch-preserving involution is z↦−z. The tournament reflection yields no inequality for Witt digits.
- [November finite-defect coefficient theorem](https://github.com/eliottcassidy2000/math/blob/665a6a98e6154f31b3ab6a99c3b011742e34ef2e/session207/coefficient-defect/PROOF.md) separates coefficient layers before imposing a shared weight. Here the correct layers are powers of the genuinely corrected first tail, not separate uncorrected term counts.

This is a one-sided source-local result, not a solution of the original Witt conjunction with two finite slot caps, an absolute-shtuka construction, or a proof of Gilbreath.
