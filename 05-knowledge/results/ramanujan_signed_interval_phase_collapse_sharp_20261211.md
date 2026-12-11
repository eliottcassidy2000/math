# Binary interval probes lose phase above a sharp 3/2 scale

**PROVED.** Let F∈Z[X], F(0)=F(1)=1, admit a binary interval window, and let c=deg F. At every split scale a>3c/2, the window set of F(X)G(X^a), for every admissible signed packet G, depends on F **only** through its first-scale numerical semigroup. The constant 3/2 is sharp: at a=3c/2 there are counterexamples for every even c≥4. At any legal a, a precise finite signature characterizes equivalence against **all** second-scale packets, and a single numerical semigroup probe recovers that signature on any bounded carry range.

This extends the [numerical-semigroup gluing law](hadamard_signed_interval_numerical_semigroup_window_dictionary_20261211.md). It is not the unrestricted [Pell next-factor classification](riemann_pell_unrestricted_signed_next_factor_exact_finite_audit_20261211.md), which can mix exponents from different residue classes.

## The exact observable

Write T={j≥0 : [X^j] F/(1−X)=1} and S_F={s≥0 : T+s⊆T}, with 0∈T and T containing all j≥c. If a∈S_F is positive, write e_r for the first point of T in residue r mod a, so T in that residue is e_r+aℕ₀. For 0≤s<a define the set (not multiset)

    D_s(F;a) = { (s+e_r−e_((r+s) mod a))/a : 0≤r<a }.

For a candidate window N=aq+s≥0, exact gluing gives legality iff q+D_s⊆S_G. Indeed the cumulative support of F(X)G(X^a) consists of the disjoint slices e_r+a T_G, so translation by N sends each slice to a single destination and tests the displayed integer height shift. As a useful boundary on the cross-cancellation question, if G is *any* normalized integer polynomial, existence of even one binary window for F(X)G(X^a) forces G to have a binary cumulative sequence: a legal window forces the product's cumulative coefficients to be binary, and the residue slices directly expose the coefficients of G(X)/(1−X). Thus at a legal a there is no hidden cross-cancellation for factors supported on aℕ₀; this does not cover undilated signed factors.

To prove necessity of the signatures, take B bounding the absolute values of all offsets under consideration. Put m=2B+1, h=m+2B and S={0}∪([m,∞)∩ℤ minus {h}). This is a numerical semigroup since 2m>h; realize it by G=(1−X)∑_(j∈S)X^j. For each d∈[−B,B], probe q=h−d. Every translated offset lands at or above m, and precisely d lands on the sole missing height h. The window aq+s fails exactly when d∈D_s. So one G, with finitely many queried windows, distinguishes every different signature over that range. It recovers no multiplicities or originating residues.

## The 3/2 collapse

For a≥c each e_r=r+a k_r, where k_r=1 on H=ℕ₀ minus T and 0 elsewhere. For 0<s<a the shifts become

    d_s(r)=k_r−k_((r+s) mod a)+floor((r+s)/a).

Their only possible values are −1,0,1,2. A value −1 occurs iff s is not in S_F: a nonwrapping pair exits T and reaches a hole, and all holes are below c≤a. The complementary directed move satisfies d_(a−s)((r+s) mod a)=1−d_s(r), so 2 occurs iff a−s is not in S_F.

We show 0 always occurs if a>3c/2; complement then supplies 1. If s≥c, r=0 works. Otherwise put t=a−c and assume 0 is missing. If s<t, two positions in the terminal zero block [c,a−1] at distance s give 0. So s≥t. Nonwrapping visits *into* the zero block force k_r=1 for r in [c−s,a−1−s]. Wrapping visits *out of* the terminal zero block force k_r=0 on their target interval [s−t,s−1]. These intervals intersect: 2s≥2t>c, and 2s≤2c−2<2a−c. This contradiction proves the claim. Hence the signature at these scales is exactly

    D_0={0};  D_s={0,1} ∪ {−1 if s∉S_F} ∪ {2 if a−s∉S_F}.

## Sharp boundary and lost data

For any k≥2 take c=2k, a=3k and two hole sets

    A=[k,2k−1],   B=[2,2k−1] minus {k}.

Both give the ordinary semigroup {0}∪[2k,∞). For A, every candidate 1≤s≤k sends k−s into the hole k, and for s>k it sends 0 into a hole. For B use the direct witness 0 for s∈B; for s=k use 1→k+1, and for s=1 use 1→2 if k≥3 and 2→3 if k=2. But D_k(A;3k)={−1,1}, since the three consecutive length-k blocks have labels 0,1,0. For B, r=0→k gives 0. The probe theorem separates them. At k=2 the packets are 1−X²+X⁴ and 1−X³+X⁴, not reciprocals. With a=6, G=1−X+X²−X³+X⁴ and N=20, the first product is binary and the second is not. From a=7 onward they cannot be distinguished by *any* second-scale packet. Degree 4 is the first possible nonreciprocal collision: before degree 4 the only degree with two distinct hole sets is 3, and they are reciprocal.

**Dictionary entry.** The operation is a cyclic rotation of residues with integer height transport. The marked shifts form a carry cocycle: two successive moves add their heights, with the extra full-turn carry when their residue increments wrap. The unmarked support of each shift is exactly what binary-window tests see. It loses multiplicity, origin and cyclic incidence; the marked starts e_r restore all of them. This is a literal cyclic-action/height reduction, not an identification with tournament orientations or a Pell greedy-forcing theorem. At the boundary a=3k even the first-scale return semigroup loses the presence of a height-zero directed move. A next test is to classify the corresponding threshold for odd conductors or to find a probe that reads multiplicity rather than support.

## Replay (Node.js)

```js
const assert=(b)=>{if(!b)throw Error("mismatch")};
const ret=(H,c,n)=>![...H].some(h=>h>=n&&!H.has(h-n));
const word=(H,a,s)=>Array.from({length:a},(_,r)=>Number(H.has(r))-Number(H.has((r+s)%a))+Math.floor((r+s)/a));
const D=(H,a,s)=>new Set(word(H,a,s));
let large=0,boundary=0;
for(let c=2;c<=11;c++) for(let b=0;b<2**(c-2);b++){
 const H=new Set([c-1]);
 for(let j=1;j<c-1;j++)if(b&(1<<(j-1)))H.add(j);
 for(let a=Math.floor(3*c/2)+1;a<=Math.floor(3*c/2)+4;a++)
  for(let s=1;s<a;s++){
   const d=D(H,a,s);
   assert(d.has(0)&&d.has(1)&&d.has(-1)===!ret(H,c,s)&&d.has(2)===!ret(H,c,a-s));
   large++;
  }
}
for(let k=2;k<=100;k++){
 const A=new Set(),B=new Set();for(let s=k;s<2*k;s++)A.add(s);
 for(let s=2;s<2*k;s++)if(s!==k)B.add(s);
 for(let s=1;s<2*k;s++)assert(!ret(A,2*k,s)&&!ret(B,2*k,s));
 assert(!D(A,3*k,k).has(0)&&D(B,3*k,k).has(0));
 boundary++;
}
function mul(f,g){
 const v=Array(f.length+g.length-1).fill(0);
 f.forEach((x,i)=>g.forEach((y,j)=>v[i+j]+=x*y));return v;
}
const append=(g,a)=>{const v=Array((g.length-1)*a+1).fill(0);g.forEach((x,j)=>v[a*j]=x);return v};
const legal=(f,g,a,N)=>mul(mul(f,append(g,a)),Array(N).fill(1)).every(x=>x===0||x===1);
assert(!legal([1,0,0,-1,1],[1,-1,1,-1,1],6,20));
assert(legal([1,0,-1,0,1],[1,-1,1,-1,1],6,20));
console.log({large,boundary,direct:2});
```

Output: 66,214 large-scale residue cases, 99 sharp-boundary pairs and two direct polynomial-product tests.
