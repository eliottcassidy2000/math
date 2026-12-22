# Tensor-lifted Prouhet denominator fences at orders six, eight and nine

For x in the 6/7 decimal Cantor set K, rational u/q in lowest terms with (q,10)=1, we give uniform **numerator-independent** exclusion radii with radical-depth exponents 1/6, 1/8, and 1/9. They do not supply the missing approximants to late pi tails. The ninth-order stencil is at the *closed* signed mass 9 threshold: overlap of the actual shifted tapes removes the two apparent carry escapes.

The stencils are:
- order 6, G2 specialization: P_6(z)=prod_(j in [1,1,2,3,4,5])(1-z^j). Degree 16; signed positive and negative masses both 6.
- order 8: P_8(z)=sum_(a in A)z^a - sum_(b in B)z^b, A={0,4,9,23,27,41,46,50}, B={1,2,11,20,30,39,48,49}. It has degree 50 and both masses 8.
- order 9: P_9(z) given by A={1,17,41,65,112,115,168,174,198}, B={0,24,30,83,86,133,157,181,197}, degree 198, both masses 9.

The last two are translated ideal solutions recorded in [Borwein, Computational Excursions, chapter 11](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3); the moment equalities and factorizations are verified below, not assumed from a listing.

Let R be the product of distinct cyclotomic factors of P. In order 6,
R_6=Phi_1 Phi_2 Phi_3 Phi_4 Phi_5, degree 10, positive mass 11.
In order 8, the orders are 1,2,3,4,5,7,8,11,13, degree 42, positive mass 7623.
In order 9, the orders are 1,2,3,4,5,7,9,11,13,17,23,29,41, degree 150, positive mass 1786829121.

For an integer stride h>=1 put B0=10^h, Q=q/gcd(q,R(B0)), and assume q|P(B0), Q>1. Set W_R to the positive mass of R. Use N=47,1325,19899 respectively for orders 6,8,9. Then

    dist(u/q, K) >= 10^(-ceil(log10(4 W_R Q))) / (180 * 10^(N h))
                 > 1/(7200 W_R Q * 10^(N h)).

The constants are deliberately coarse but explicit. For a repeated-prime denominator write D=ord_rad(q)(10), f_p=v_p(10^D-1), e_p=v_p(q), M=q/gcd(q,10^D-1). Choose

    h_r=D prod_(p|q) p^max(0,ceil(e_p/r)-f_p).

LTE guarantees q|P_r(10^h_r) and h_r<=D M^(1/r): because f_p>=1, ceil(e_p/r)-f_p <= (e_p-f_p)/r whenever the left side is positive. For p|q, p odd !=5, the squarefree cyclotomic R contributes actual valuation v_p(10^h-1) plus the number of p-power orders present in its list. In particular for every fixed prime p!=2,5 and sufficiently large e, Q>1 for q=p^e. Thus
    dist(u/p^e,K) >= 10^(-C_p p^(e/9))
for all reduced numerators and an explicit C_p (ultimately order 9), a strictly smaller exponent than the direct fourth-root or signed-grid bounds. For shallow residual orders where Q=1 this theorem says nothing; use the lower-order clocks or exact hulls. Constants N are large, so this is primarily a high-depth asymptotic improvement and not a claim of better practical bounds for every small q.

## 1. Digitwise transfer including the mass-nine edge

Let x_j={B0^j x} for a clean tape x, and let d_{j,n} be the P-weighted sum of the binary digits at column n in samples x_j,...,x_(j+d) (d=deg P). Since P(1)=0, the real signed sum S_j equals sum_(n>=1) d_{j,n} 10^-n, and S_j=P(B0) B0^j x modulo integers. For mass at most 8, |S_j|<=8/9. If its distance to an integer is less than 10^-L/9, the integer must be zero and all first L coefficients must vanish: the first nonzero coefficient at n has contribution >= (1-8/9)10^-n in absolute value.

Mass 9 needs a physical correction. The order-nine PTE has opposite signs at indices 0 and 1. A run of h+1 successive columns with d_{j,n}=9 is impossible: a plus bit of the shift-h tape and minus bit of the zero-shift tape would prescribe opposite values at an overlapping position. The same holds for -9. Consequently the real sum is at least 10^(-(h+1)) away from either endpoint +1,-1. If its first nonzero digit coefficient is at n, cancellation by the maximally opposite tail of all 9s is impossible: among the next h+1 coefficients one misses that extreme by at least 1. Therefore |S_j|>=10^(-(n+h+1)). So a circular norm <10^(-(L+h+1)) forces first L digit coefficients to vanish, despite the signed mass equaling base minus one. This uses literal overlapping shifts of ONE binary tape; treating the samples as arbitrary independent Cantor points would lose the conclusion.

Suppose |x-u/q|<10^-L/(180 B0^N). Then for j=0,...,N-d-1, since |P(B0)|<=18 B0^d and q|P(B0),

    ||P(B0) B0^j x|| < 10^(-L)/(10 B0)=10^(-(L+h+1)).

Hence for each of the first L digit columns, its N bits satisfy the exact P recurrence at every available position.

## 2. Tensor-square closure of a finite binary recurrence

Let P have degree d, nonzero constant and leading coefficient, and suppose b_0,...,b_(N-1) are binary and obey its homogeneous recurrence at every available j. When N=d(d+1)/2+d, this finite fragment extends to an actually binary infinite P-recurrent sequence.

Indeed extend the first d bits uniquely by the companion matrix A. The observable b_j²-b_j is a linear read on the direct sum of the companion state and its symmetric-square tensor state. Its dimension is exactly d+d(d+1)/2. Cayley-Hamilton gives a monic recurrence of that order for the observable. The first N values vanish by hypothesis, hence all vanish. The resulting binary state is finite-valued, and the companion map is invertible because P(0) is nonzero, so a repeated state yields a periodic orbit from its first state, not a transient. A periodic sequence with P recurrence has Fourier support only among the roots of unity shared by P; therefore R(S)b=0. In particular the first R-weighted column read is zero. This is the needed tensor lift; we do not assume a finite P-recurrence automatically has a binary continuation.

For the degree-16 G2 filter one can improve N to 47 by a complete tiny graph: the states are 16-bit words, append the unique bit satisfying P when it exists. Both outdegree and indegree are at most one since both extreme coefficients are 1. The exact graph has 23,552 edges, largest noncyclic path of 31 states, and cycle counts {1:2,2:1,3:2,4:3,5:6}. A 47-bit fragment contains 32 states, so it belongs to a cycle; every listed cycle is killed by R_6. For the illustrative degree-22 six-mass ideal PTE pair {0,5,6,16,17,22} and {1,2,10,12,20,21}, the analogous path maximum is 61 and cycle periods 1,2,3,4,5,7, so N=83. The shorter G2 version is the one used above.

Once R annihilates first L digit columns, ||R(B0)x|| <= W_R 10^-L/9. But ||R(B0)u/q||>=1/Q by reduction. Take L=ceil(log10(4 W_R Q)); then 10^-L<=1/(4 W_R Q), and the rational-approximation transfer error is
|R(B0)| epsilon <= 2W_R B0^deg(R) * 10^-L/(180 B0^N) <= 1/(360Q).
Thus ||R(B0)u/q||<1/Q, contradiction.

## 3. Exact verification of the moment and cyclotomic marks

In order eight the common sums for moments 0 through 7 are 8,200,7652,323900,14371316,655164500,30385393052,1425691909100; the eighth moments differ. Order nine uses the reflected pair in the published list and has exact moment equalities 0 through 8. The complete cyclotomic factors, with multiplicities, are:
- order 6: (1,6),(2,2),(3,1),(4,1),(5,1).
- order 8: (1,8),(2,2),(3,1),(4,1),(5,1),(7,1),(8,1),(11,1),(13,1).
- order 9: (1,9),(2,1),(3,1),(4,1),(5,1),(7,1),(9,1),(11,1),(13,1),(17,1),(23,1),(29,1),(41,1), plus a degree-40 residual.

The residual has no further cyclotomic factors: exact division by every Phi_j for j<=300 was performed, and the elementary bound phi(j)>=sqrt(j/2) reduces the possible untested degrees to j<=3200. A totient sieve shows the largest j with phi(j)<=40 is 150. The cyclotomic radical is thus exactly as stated. All three R masses follow by multiplying the distinct factors and summing positive coefficients. For high p-depth, the valuation guard is exact because Phi_j(1) equals p for j a positive power of p and is 1 otherwise (for j>1), and LTE gives exactly valuation one for p-power Phi evaluated at B0=1 mod p.

Here is a compact replay for polynomial marks and the small G2 recurrence graph (all polynomial division is integer and no floating-root test is used).

```js
function mul(a,b){let r=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r}
function divide(a,b){a=a.slice();let q=Array(Math.max(0,a.length-b.length+1)).fill(0n);for(let i=a.length-b.length;i>=0;i--){let z=a[i+b.length-1];if(z%b.at(-1)!==0n)return null;q[i]=z/b.at(-1);for(let j=0;j<b.length;j++)a[i+j]-=q[i]*b[j];}return a.every(v=>v===0n)?q:null}
function pair(A,B,r){for(let k=0;k<r;k++){let v=S=>S.reduce((s,x)=>s+BigInt(x)**BigInt(k),0n);if(v(A)!==v(B))throw Error("moment")}
 let P=Array(Math.max(...A,...B)+1).fill(0n);for(let a of A)P[a]++;for(let b of B)P[b]--;return P;}
let P6=[1n];for(let j of [1,1,2,3,4,5]){let f=Array(j+1).fill(0n);f[0]=1n;f[j]=-1n;P6=mul(P6,f)}
let P8=pair([0,4,9,23,27,41,46,50],[1,2,11,20,30,39,48,49],8);
let P9=pair([1,17,41,65,112,115,168,174,198],[197,181,157,133,86,83,30,24,0],9);
function marks(P){let G=P.slice(),R=[1n],cycl=[null],fac=[];for(let n=1;n<=300;n++){let f=Array(n+1).fill(0n);f[0]=-1n;f[n]=1n;for(let r=1;r<n;r++)if(n%r===0)f=divide(f,cycl[r]);cycl[n]=f;let count=0;while(G.length>=f.length){let Q=divide(G,f);if(!Q)break;G=Q;count++}if(count){fac.push([n,count]);R=mul(R,f);}if(G.length===1)break;}return {fac,rd:R.length-1,W:String(R.reduce((s,x)=>s+(x>0n?x:0n),0n)),residualDegree:G.length-1}}
let phi=Array.from({length:3201},(_,i)=>i);for(let p=2;p<=3200;p++)if(phi[p]===p)for(let j=p;j<=3200;j+=p)phi[j]-=phi[j]/p;
if(phi.slice(301).some(x=>x<=40))throw Error("remaining possible cyclotomic orders");
for(let P of [P6,P8,P9])console.log(marks(P));
let c=P6.map(Number),d=c.length-1,N=2**d,succ=new Int32Array(N).fill(-1),pred=new Uint8Array(N);
let edges=0;
for(let x=0;x<N;x++){let s=0;for(let i=0;i<d;i++)s+=c[i]*((x>>(d-1-i))&1);let b=-s/c[d];if(b===0||b===1){let y=(2*x+b)%N;succ[x]=y;pred[y]++;edges++}}
let seen=new Uint8Array(N),pathMax=0,cyc={};
for(let i=0;i<N;i++)if(!pred[i]){let x=i,n=0;while(x>=0&&!seen[x]){seen[x]=1;n++;x=succ[x]}pathMax=Math.max(pathMax,n)}
for(let i=0;i<N;i++)if(!seen[i]){let x=i,n=0;while(!seen[x]){seen[x]=1;n++;x=succ[x]}cyc[n]=(cyc[n]||0)+1}
if(edges!==23552||pathMax!==31||JSON.stringify(cyc)!=='{"1":2,"2":1,"3":2,"4":3,"5":6}')throw Error("graph");
```

## Three structural archive joins

[Ideal Prouhet pairs as glued integer multipartite book collisions](https://github.com/eliottcassidy2000/math/commit/b326b29cec21a6a97ca85d311cd5b0c58dc959ac) uses equal power sums to retain one exact residual graph mark; here they raise the local nilpotent order while keeping signed observer mass small. [Catalan tensor fidelity and finite degree cutoff](https://github.com/eliottcassidy2000/math/commit/b29c6dec7a90b5262aff659ffdef7ed78fb3a741) explicitly treats tensor powers as algebraic rather than as independent samples; the symmetric-square lift here exactly certifies the nonlinear binary equation. [July transitivity as the rational-normal-curve vertex](https://github.com/eliottcassidy2000/math/commit/2491625a69194c17ca5e1477d981e9c638da506c) separates a nilpotent repeated-root boundary from the surviving unit-frequency data. The present recurrence likewise loses generalized root multiplicities on genuinely periodic binary solutions; that loss is the key arithmetic contraction, not a heuristic spectral identification.

The remaining obstacle is the construction of approximations to the specific late tails of pi within these radii. No generic rational approximation or base-normality statement has been assumed.
