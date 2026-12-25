# Birthday-square short clusters: an exact Lambert coefficient

Let M=2^s, q=M², and G be the reverse duration permutation G(0)=−1, G(x+1)=9G(x)+7 mod q; equivalently G(x)=(−9^x−7)/8 with the numerator understood 2-adically. Pick two independent uniform cyclic origins; N counts graph points in the M×M rectangle. This is the literal graph from [duration spectrum](https://github.com/eliottcassidy2000/math/commit/4f0facce90e16335a645c99cf87f3ea575f95f42). It is not an independent random permutation.

## A sharp coefficient for the logarithmically clustered lane

For fixed k≥3, restrict the kth falling-factorial moment to tuples whose horizontal span, using the order inside the sampled horizontal interval, is at most L=floor(log_9(M/4)). Then

    lim M E[(N)_k ; short-span tuples] = C_k
    C_k = k! sum_{g≥1} sum_{d≥k−1} A_(k−2)(d) (9^g−1)/(9^(gd)−1),
    A_r(d) = sum_{t|d} μ(t) binom(d/t−1,r).

The notation on the left means the expected number of ordered distinct k-tuples satisfying the span restriction, not a conditional expectation of N. For k=3, A_1=φ. Approximate constants k=3,4,5,6: 0.834270705973, 0.378795849059, 0.234609686445, 0.175798830689. This extracts a positive explicit O(1/M) contribution, not the first correction of the *full* moment.

Proof. Fix an offset template 0<a_1<...<a_(k−1)=D, g=gcd(a_i). Put B=(9^g−1)/8, S_i=(9^a_i−1)/(9^g−1), P=max S_i. The gcd of the S_i is one by the Euclidean repunit identity. With W=8G(x)+7, the differences of graph values are B W S_i modulo q. When all values fit in one vertical M-window, lift them to that window and write y_i as differences from y_0. Then S_i y_j−S_j y_i is divisible by q and has absolute value <2PM≤q/2, so it vanishes. By Bezout, y_i=S_i z for an integer z, congruent to BW mod q. Conversely these short differences fit in exactly (M−P|z|)_+ vertical windows. This includes cyclic boundary crossings because lifts are made in the chosen window, not at zero. Thus for fixed x uniform and vertical origin uniform the exact probability is

    h/q² sum_{z≡7B mod h} (M−P|z|)_+,    h=2^(3+v_2(g)).

Indeed W is uniform in 7 mod8 and multiplication by B gives the indicated uniform residue coset. For the chosen span 2P≤M and h≤8g≤8L. The triangular tent sum times h differs from its integral M²/P by O(h M) (bounded variation 2M). Therefore the probability is 1/(P M²)+O(h/M³). There are M−D horizontal placements per template, and k! orderings. On multiplying by M, the summed O(h/M³) term contributes O(L^k/M)→0. The main term is k! sum (1−D/M)/P. Since k≥3 implies g≤D/2 and P≥9^(D−g)≥9^(D/2), this sum converges absolutely, dominated by binom(D−1,k−2)9^(−D/2). Group by D=gd; the primitive internal offset choices have gcd one with d, so inclusion-exclusion gives A_r(d). This proves the limiting coefficient by dominated convergence. This uses the local unequal-offset relation, not an assumption of higher-order independence.

## A parallel-slope firewall

A second exact calculation removes a different source of dependence. Write x=x_low+iM. Binomial expansion yields G(x)=b_x+M(c_x+i a_x mod M) with slope a_x=(8b_x+7) times an odd constant modulo M, b_x=G(x_low) mod M. In each fixed pair of low origin residues, the literal lines for high origin (i,j) are

    j=a_x i+c_x+a_x [x_low<x0]−[b_x<y0] mod M.

Equal slopes are equivalent to congruence of x_low modulo M/8, since G is a 2-adic isometry. For M≥64 no three such equal-slope lines can coincide. Here is a direct determinant proof without enumerating the intercepts. Inside the sampled horizontal window order the eight possible inputs in one residue class mod A=M/8 as consecutive A strides; their vertical values modulo q are
    Y_h=Y_0+h δ+binom(h,2) C,  0≤h≤7,
where C=(9^A−1)δ has exact valuation 2s−3; the cubic and higher differences vanish modulo q. This follows from v2(9^A−1)=s and δ=(9^A−1)(8G+7)/8. For three indices with offsets 0<a<b≤7 after translating the first, their short vertical lifts satisfy
    a(Y_b−Y_0)−b(Y_a−Y_0) ≡ ab(b−a) C/2 mod q.
If their original indices have mixed parity, exactly one of a,b,b−a is even, its valuation at most two. The right side has valuation 2s−3 or 2s−2, hence every integer representative has absolute value at least q/8. The left side has absolute value ≤b(M−1)<7M≤q/8 for M≥64 (strict inequality uses M≥64). Contradiction. If all three indices have the same parity, instead use stride 2A and indices 0<a<b≤3, necessarily mixed parity; C now has valuation 2s−1 and ab(b−a)/2 is odd. Its minimum magnitude q/2 exceeds 3M. Contradiction. Thus no triple of equal slopes at any high origins. This is consistent with the stronger finite one-pair-per-slope certificate.

The expected number of unordered equal-slope pairs in a birthday rectangle is exactly 11/(4M) for s≥3. To see this, horizontal spacing must be tM/8 for t=1..7. For each stride a its delta is uniform on one coset modulo 2^(3+v2(a)); averaging (M−|delta|)_+ gives pair probability relative to 1/M² of 1 for t odd, 1/2,0,3/2 for t=2,4,6. For t odd the modulus divides M, so the tent has average exactly M²/modulus; for t even the coset is 3a mod 2^(3+v2(a)), giving the listed values by direct two-sided tent sums. Weight by M−a, yielding 11/(4M). Equivalently, at uniform low origins the mean number of coincident line pairs before choosing high origins is 11/4. Deleting all duplicates from the count alters its distribution in total variation by at most 11/(4M); no assertion about high moments of the exceptional event follows just from that TV bound.

## Replays

The following verifies the literal short-offset weighted numerator q² times the probability at 6 unequal/equal templates. All matched.
```js
function chk(M,A){let q=M*M,g=A.reduce((a,b)=>{while(b){[a,b]=[b,a%b]}return a},0),r=9**g,P=(9**A.at(-1)-1)/(r-1);let B=A.map(a=>(9**a-1)/8),bg=(r-1)/8,gg=8*(g&-g);
function short(x){x=(x%q+q)%q;return x>q/2?x-q:x}
let sum=0;for(let w=7;w<q;w+=8){let d=B.map(b=>short(b*w)),span=Math.max(0,...d)-Math.min(0,...d);sum+=Math.max(0,M-span)*8}
let pred=0;for(let d=-Math.floor((M-1)/P);d<=Math.floor((M-1)/P);d++)if((d-7*bg)%gg===0)pred+=gg*(M-P*Math.abs(d));return {M,A,sum,pred}}

for(let A of [[1,2],[1,3],[2,3],[2,4],[1,2,3],[1,3,4]]){
 let r=chk(A.at(-1)>=4?2048:1024,A);console.log(r);if(r.sum!==r.pred)throw Error("mismatch")
}
```
The next enumerates low-origin coincident line pairs, including all boundary carries. At M=8,16,32 maximum multiplicity 3 occurs; at M=64,128,256 maximum 2. Mean pair count 2.75 in all six.
```js
function test(s){let M=2**s,q=M*M,G=Array(M+1);G[0]=q-1;for(let x=1;x<=M;x++)G[x]=(9*G[x-1]+7)%q;
let b=G.slice(0,M).map(x=>x%M),c=G.slice(0,M).map(x=>Math.floor(x/M)),v=((G[M]-G[0]+q)%q)/M, // a_0 odd, slope factor (8b+7)/(8b0+7) mod M
 inv=1;while((inv*(8*b[0]+7))%M!==1)inv+=2;let a=b.map(x=>(v*inv*(8*x+7))%M);
let counts=0,max=0,hist={};for(let x0=0;x0<M;x0++)for(let y0=0;y0<M;y0++){let seen=new Map(),r=0;for(let x=0;x<M;x++){let z=(c[x]+a[x]*(x<x0)-(b[x]<y0)+M)%M,key=a[x]*M+z;let t=seen.get(key)||0;seen.set(key,t+1);r+=t;max=Math.max(max,t+1)}counts+=r;hist[r]=(hist[r]||0)+1}
return {s,M,mean:counts/M/M,max,hist}}

for(let s=3;s<=8;s++){let r=test(s);console.log(r);if(r.mean!==2.75||(s>=6&&r.max>2))throw Error("bad parallel cohort")}
```

## Crosswalk and next target

[Pair-normalized Pascal caps](https://github.com/eliottcassidy2000/math/commit/7867ec3aa498c1a68967acccda4676c941193122), [moment-tail decomposition](https://github.com/eliottcassidy2000/math/commit/eb365f33823562e249ac53b0e32b43e9775f7301), [literal prime-power line bank](https://github.com/eliottcassidy2000/each-problem/commit/9ba53d351c496f92d421e7f9e83c57a860ba0040) and [six-read component quotient](https://github.com/eliottcassidy2000/math/commit/6b3c5d58add253b1d49df32503ad3a5064df2190). The common mechanism is separating a small marked dependence lane from the mainstream. The short-span Lambert coefficient and the parallel-slope firewall do not control long-span, distinct-slope concurrency. Neither proves a birthday Poisson limit nor Collatz descent.
