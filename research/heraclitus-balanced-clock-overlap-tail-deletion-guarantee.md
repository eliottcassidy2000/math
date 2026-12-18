# Overlap tails sharpen the arbitrary balanced-clock deletion guarantee

The signed-projector [previous guarantee](https://github.com/eliottcassidy2000/math/blob/3e24783387e270e12a9c9dd7ec1b0a8dc950da5c/research/weil-balanced-clock-signed-projector-near-full-deletion-radius.md) allows any five complementary pairs at 12 ports, or 46 pairs at 16. Counting the multiplicities of the large projector entries separately from their values gives **11 pairs at 12 and 101 pairs at 16**. These numbers still guarantee positive mass on *every* survivor, exact pair reads, and optimal 1/(n−1) worst proper-cut leakage. They are not asserted to be the largest feasible batches.

## Signed tails, rather than k times a maximum

Use the balanced slice Ω, M=|Ω|, its protected projection P and K=MP. For one row of K, let A be the sum of the k largest positive entries divided by M, with zeros if fewer than k, and B the sum of the k largest magnitudes of negative entries divided by M. This does not depend on the row. If A+B<1, every principal submatrix of P of size k has row absolute sum below one. For any prescribed complement-closed F of size k put u(λ)=(I−λP_F)^−1 1. Until the first coordinate becomes zero, all are positive and the largest is at most 1/(1−A) by its fixed-point equation. At a putative first zero the right side is at least 1−B/(1−A)>0. Thus u=u(1)>0. The repaired density 1−(I−P)u (u extended by zero) is positive at every survivor by the same bound and zero on F by construction. Pair and complement arguments are as before.

For a named even cut S with residual r=χ_S−Pχ_S, let U^+ and U^− be the sums of the largest k positive entries of r and −r (not divided by M). The new cut value lies between
```
μ_s−U^+/[M(1−A)]     and     μ_s+U^−/[M(1−A)].
```
Indeed each correction coefficient is nonnegative and at most 1/(1−A); charge only the entries of the appropriate sign. Thus it suffices that the displayed interval lie inside [−1/(n−1),1/(n−1)] for every even 4≤s≤n/2. Odd cuts vanish by complement symmetry; complement also reduces the remaining even cuts. There is no assumption that the worst rows or largest residual layers can occur simultaneously.

## Two exact multiplicity tables

Write d=(n−1)(n−2)/2. The projection has rank d: if a linear combination of pair functions is constant on the balanced slice, a double swap on any four distinct coordinates gives a_(ik)+a_(jl)=a_(il)+a_(jk) for its coefficients. These equalities force a_(ij)=b_i+b_j: fix two anchor vertices, use equal row differences on all other vertices, then use a rectangle involving both anchors to set their same missing constant. Such vertex sums are all relations modulo constants, by total balance, so the pair rows modulo constants have dimension binom(n,2)−n. Hence the [signed kernel formula](https://github.com/eliottcassidy2000/math/blob/3e24783387e270e12a9c9dd7ec1b0a8dc950da5c/research/weil-balanced-clock-signed-projector-near-full-deletion-radius.md) has exact coefficient (n−3)(n−1)/[2n(n−2)] in front of the centered squared dot product. If j is intersection size with the row state, its dot product is 4j−n, occurring binom(n/2,j)^2 times. This yields A,B.

For a named s-cut, the index j is the number of occupied ports in S, with multiplicity binom(s,j)binom(n−s,n/2−j). The residual uses the [two-shore projection formula](https://github.com/eliottcassidy2000/math/blob/12dfe72aa75da8e830440af04a23429efebaeab9/research/weil-balanced-clock-batched-deletions-exact-cut-residual.md) with X=2j−s. It gives U^± without any census of deleted sets. Thus this calculation, while finite, certifies **all** deletion choices at those batch sizes.

```js
function bound(n){
 const C=(a,b)=>{if(b<0||b>a)return 0n;let t=1n;for(let i=0;i<b;i++)t=t*BigInt(a-i)/BigInt(i+1);return t;};
 const m=n/2,u=BigInt(n),M=C(n,m),D=2n*u*(u-2n)*M;
 const tail=(arr,k,sign)=>{let t=0n;for(const [v,l] of arr.map(([v,l])=>[sign*v,l]).sort((a,b)=>a[0]>b[0]?-1:1)){if(v<=0n||k<=0n)break;const x=k<l?k:l;t+=x*v;k-=x;}return t;};
 const kk=Array.from({length:m+1},(_,j)=>{const x=BigInt(4*j-n),w=C(m,j);return [2n*u*(u-2n)+(u-3n)*((u-1n)*x*x-u*u),w*w];});
 const chi=(s,j)=>(s-j)%2?-1n:1n;
 const moment=s=>Array.from({length:s+1},(_,j)=>chi(s,j)*C(s,j)*C(n-s,m-j)).reduce((x,y)=>x+y,0n);
 const tests=[];
 for(let s=4;s<=m;s+=2){const v=BigInt(s),c=moment(s),d=moment(s-2),B=2n*((u-v)**2n-1n)*(u-1n),E=B*M;
 const vals=Array.from({length:s+1},(_,j)=>{const z=BigInt(2*j-s);return [chi(s,j)*E-B*c-(u-1n)*(u-3n)*d*((u-1n)*z*z-v*(u-v)),C(s,j)*C(n-s,m-j)];});
 tests.push([c,E,vals]);}
 function ok(k){const a=tail(kk,k,1n),b=tail(kk,k,-1n);if(a+b>=D)return false;
 return tests.every(([c,E,v])=>tail(v,k,1n)*D*(u-1n)<=(M+(u-1n)*c)*E*(D-a)&&tail(v,k,-1n)*D*(u-1n)<=(M-(u-1n)*c)*E*(D-a));}
 let l=0n,h=M/2n+1n;while(l+1n<h){const k=(l+h)/2n;if(ok(2n*k))l=k;else h=k;}
 return String(l);
}
for(const [n,k] of [[10,"4"],[12,"11"],[14,"30"],[16,"101"],[18,"359"],[20,"1104"]])
 if(bound(n)!==k)throw Error("tail radius");
```

Holding fixed the protected pair registers is the same operation as before. What changes is paying only for the overlap layers with enough copies to fit the forbidden batch, and only for the harmful sign of each observable. No conclusion about arithmetic divisors follows.
