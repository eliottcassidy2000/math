# Every retained set of Witt contact digits has its own ladder

This extends [Gauss's consecutive-digit Taylor ladder](https://github.com/eliottcassidy2000/math/blob/7a7b93ad79d2448f373ea98b81d2c769f160f4b5/research/witt-higher-third-sector-contact-jet-ladder.md), itself an extension of the [third-sector diagonal contact](https://github.com/eliottcassidy2000/math/blob/b5a9342f9f728d3daa1b4d799fecff23f7f70b6e/research/witt-original-shear-diagonal-contact-and-two-exact-kernels.md). The new points are generic nonsingularity for **every** choice of digits and Taylor columns; an explicit finite-extension size sufficient for simultaneous specialization; and a sharp prime-field obstruction.

## All minors, not just the consecutive determinant

Let C_(n,k) be the coefficient of z^k in (V+_W[z])_n−V_n for 1≤k≤r<p, with C_(0,1)=1 and C_(0,k)=0 otherwise. Gauss's ghost recursion in characteristic p is

    C_(n,k)=Σ_(i<n) Σ_(j≤k) (−1)^j/j · V_i^(p^(n−i)−j) · [z^k] Δ_i^j,
    Δ_i=Σ_(k=1)^r C_(i,k) z^k.

Pick any increasing n_1<...<n_s, n_1≥2, and any increasing k_1<...<k_s≤r. The corresponding determinant is nonzero in F_p[V_0,...,V_(n_s−1)]. In fact rows before the last are independent of V_(n_s−1). The coefficient of V_(n_s−1)^(p−k_s) in the last row is zero in columns k<k_s and equals (−1)^k_s/k_s · C_(n_s−1,1)^k_s in column k_s. The coefficient of this power in the determinant is exactly that polynomial times the smaller selected minor. Induct on s, using the empty minor 1. The first coefficient C_(n−1,1) is not identically zero: it specializes to −1 at V_0=1 and V_i=0 for 0<i<n−1.

The normalized ratio Z_n=W_0^(p^n)W_n/W_1^(2p^(n−1)) changes these rows only by spectator units through order r<p. Thus any r retained digits from a declared collection of N reconstruct the full r-contact ladder. For the genuine source jet choose e>n_max and require (e−i)p^i>re for every 1≤i≤n_max, for example e≥n_max+1 with n_max≥r+1 and r<p. For the example inequality, i=1 follows from p≥r+1 and e≥r+2. For i≥2 the values (e−i)p^i increase over i<e, and at i=2 the inequality follows from e≥r+2 and p≥r+1. Therefore all nonhead source digits cost more than re, so deleting probes does not change the marked orders e,2e,...,re. This is a local statement in the generic chart. Neither denominator cost nor original slot caps can be read from the nonsingular minors alone.

## Uniform finite-field specialization

For a chosen list of N digit indices, fix V_0≠0, and assign other spectator coordinates in increasing order. At an unobserved row only ensure C_(i,1)≠0. With earlier C_(i−1,1) nonzero, this excludes at most p−1 candidates for V_(i−1). At the j-th observed row, for each new selected minor impose its nonvanishing. They are individually nonzero polynomials in the new spectator coordinate by the coefficient identity above and the already nonzero smaller minors. Each has degree at most p−1, and their number is

    Σ_k binom(j−1,k−1) binom(r,k) = binom(j+r−1,r−1).

The 1×1 minor with k=1 already retains C_(i,1) for subsequent steps. At V_1 also avoid zero for normalized denominators. Consequently a field of characteristic p and size q>(p−1)binom(N+r−1,r−1)+1 always supports a specialization where every minor stays nonzero. The displayed bound is sufficient, not a least-field-size claim. For arbitrary coefficient packets after specialization, the N-by-r map has distance exactly N−r+1: any r rows determine the packet, and any r−1 rows have a nonzero kernel of dimension one. This gives an exact loss budget of N−r known row erasures, and the usual unique reconstruction threshold 2f+s≤N−r for f wrong and s erased rows. This statement concerns the linearized *marked jet packet*, not arbitrary errors in integral source polynomials.

## Prime-field obstruction: the first coefficient necessarily dies

For V_i in F_p, each nonzero V_i satisfies V_i^(p^j−k)=V_i^(1−k). Since all exponents in the recursion are positive, the zero spectators contribute nothing. In the truncated ring modulo z^(r+1) the recursion therefore collapses to the one-step law

    Δ_(n+1)=Δ_n                        if V_n=0,
    Δ_(n+1)=Δ_n−V_n log(1+Δ_n/V_n)    if V_n≠0.

The truncated logarithm stops before p; no characteristic-p denominator problem occurs. The first Δ_1 has nonzero linear term (−1) when V_0≠0. Each subsequent nonzero spectator cancels the current leading term and **doubles** its z-order until it exceeds r, because the new leading coefficient is the old coefficient squared divided by 2V_n. Zero spectators do not change it. The denominators demand V_1≠0, so all valid prime-field specializations have first Taylor column identically zero for n≥2. Thus no valid prime-field specialization can retain the ladder, not merely the simultaneous minors. This loss differs from the generic spectator-head valuation of [the denominator price](https://github.com/eliottcassidy2000/math/blob/9a70fee71cf788db454a8a8edc39a4b7f32ee97a/research/witt-higher-contact-exact-spectator-denominator.md) and [the Smith profile](https://github.com/eliottcassidy2000/absolute-shtuka/blob/547f0ee824b0f26b21cf22d6e8d7bdbb8ef1a102/sources/witt-higher-contact-spectator-complete-smith-profile.md).

A quadratic extension already suffices in some cases. Encode a+bθ as a+pb, θ²=d. Exact finite examples for the unnormalized matrix, using all rows n=2 through n_max:

| p | d | r | N | V | All minors checked |
|---:|---:|---:|---:|---|---:|
| 5 | 2 | 2 | 4 | (9,22,8,16,24) | 14 |
| 7 | 3 | 3 | 3 | (36,21,24,45) | 19 |
| 11 | 2 | 3 | 4 | (60,100,27,49,4) | 34 |

These are examples, not an assertion that F_(p²) always suffices. The tests below check all nonempty square minors, not only those on the first r available rows.

```js
function combinations(A,k){
 if(!k)return [[]];let s=[];for(let i=0;i<=A.length-k;i++)for(let x of combinations(A.slice(i+1),k-1))s.push([A[i],...x]);return s;
}


function setup(p,r,nmax,d,nseed=1500){
 const q=p*p,m=x=>(x%p+p)%p;
 const add=(x,y)=>m(x%p+y%p)+p*m(Math.floor(x/p)+Math.floor(y/p)), sc=(x,a)=>m((x%p)*a)+p*m(Math.floor(x/p)*a);
 const mul=(x,y)=>{let a=x%p,b=Math.floor(x/p),c=y%p,e=Math.floor(y/p);return m(a*c+d*b*e)+p*m(a*e+b*c);};
 const pow=(a,n)=>{let b=1;for(;n;n=Math.floor(n/2)){if(n%2)b=mul(b,a);a=mul(a,a);}return b;};
 const inv=Array.from({length:p},(_,i)=>i?pow(i,p-2):0);
 const prod=(a,b)=>{let c=Array(r+1).fill(0);for(let i=0;i<=r;i++)for(let j=0;i+j<=r;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c;};
 let st=19937,next=()=>{st=(Math.imul(1664525,st)+1013904223)>>>0;return (st>>>3)%q;};
 function packet(V){let C=[[0,1,...Array(r-1).fill(0)]];
  for(let n=1;n<=nmax;n++){
   let c=Array(r+1).fill(0);
   for(let i=0;i<n;i++){
    let a=[1,...Array(r).fill(0)];
    for(let j=1;j<=r;j++){a=prod(a,C[i]);let f=sc(mul(inv[j],pow(V[i],p**(n-i)-j)),j%2?-1:1);
      c=c.map((x,k)=>add(x,mul(f,a[k])));}
   } C.push(c);
  }
  return C.slice(2).map(row=>row.slice(1));
 }
 function det(A){
  if(!A.length)return 1;
  return A[0].reduce((s,x,i)=>add(s,sc(mul(x,det(A.slice(1).map(r=>r.filter((_,j)=>j!==i)))),i%2?-1:1)),0);
 }
 outer:for(let i=0;i<nseed;i++){
   let V=Array.from({length:nmax},next);if(!V[0]||!V[1])continue;
   let A=packet(V), n=0;
   for(let k=1;k<=r;k++)for(let I of combinations(A,k))for(let J of combinations([...Array(r).keys()],k)){
    if(!det(I.map(a=>J.map(j=>a[j]))))continue outer;n++;
   }
   return {p,r,nmax,d,V,A,n,trial:i+1};
 } return null;
}
for(const [p,r,n,d,total] of [[5,2,5,2,14],[7,3,4,3,19],[11,3,5,2,34]]){
 const a=setup(p,r,n,d);
 if(!a||a.n!==total) throw Error("minor audit failed");
 console.log(a);
}
```
