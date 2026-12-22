# Indexed growing-wheel counterfeits with asymptotically MINIMAL global maximal gap

2026-12-22. Strengthens [Fermat's exact parity, rank pins and endpoint countermodel](https://github.com/eliottcassidy2000/math/blob/568b711d9ff23d020b1f3bf5a7dc0d90dd7c8b12/research/fermat-gilbreath-sharp-named-read-packing-and-indexed-wheel-growth-obstruction.md) and distinguishes it from [Weil's actual-position growing-wheel small-gap tape](https://github.com/eliottcassidy2000/math/blob/683219055a64f6ce553fade1c400b5b4d862eb81/research/weil_gilbreath_growing_wheel_cramer_gap_countermodel_20261214.md). Fermat's final reserve gap was large. Here the bad apex is made in the true early cone and the remaining density slack is distributed across the entire tape. The result is a countermodel to a finite-data relaxation, NOT to Gilbreath for consecutive primes. The cap is global at terminal height, not a pointwise bound in the left-end coordinate of every gap.

## 1. The strengthened finite-data theorem

Write p_0=3,p_1=5,... and L=log N. Fix a finite true initial prefix, any finite set of true named-rank pins and excluded composite labels. Fix any finite set of fractions 0<alpha_1<...<alpha_k<1 (or none). Let c_N be a possibly growing sieve cutoff and m_N an even modulus at least 2. Assume

    R_N=max(c_N, largest prime factor of m_N, all fixed pinned values,
            all excluded labels, L^(1/4)) = o(sqrt L),
    m_N (1+c_N²) = o(L).

For any desired positive integer A_N=o(L), there exists for all sufficiently large N an increasing tape of odd integers q_0,...,q_N such that:

* it agrees with the true growing prefix through the first prime exceeding R_N (and hence every fixed pin) and avoids the fixed composite exclusions;
* ALL physical ranked residues q_i mod m_N equal p_i mod m_N, each q_i survives division by primes<=c_N except for the small true primes themselves, and q_N=p_N;
* q_floor(alpha_j N)=p_floor(alpha_j N) for every given macroscopic anchor;
* some normalized half-gap apex is >=A_N, at an index tending to infinity if N grows, and if A_N>=2 this is a Gilbreath failure on that tape (or a failure already occurred);
* max_i(q_i-q_(i-1)) <= (1+o(1)) log N.

Because max gap >=(p_N-3)/N=(1+o(1))log N for **every** tape satisfying the same endpoints, the compatible bad tape has asymptotically minimal global maximal gap. This is a stronger obstruction than merely fitting a global O(log² N) cap. Uniformly on the tail after the special gap, all newly constructed gaps are (1+o(1))log N; the constructed tape is not required to have the true distribution of gaps.

## 2. Proof: local bad cone, then balanced physical spacing

For an indexed residue a mod m_N that is coprime to m_N, integers x=a+m_N t cannot be divisible by primes dividing m_N. For each remaining prime in the odd wheel, one residue class of t is forbidden. CRT simultaneously translates these classes to the zero classes. The maximum waiting distance in physical x is thus at most

    J_N = m_N j(Q_N) + m_N,

where Q_N is the product of odd wheel primes not dividing m_N and j is the Jacobsthal waiting bound. The extra m_N permits a real starting point. By [Iwaniec's Jacobsthal theorem](https://doi.org/10.1515/dema-1978-0121), j(Q_N) = O((1+c_N)^2). Therefore J_N=o(L). This bound works for EVERY named residue that occurs after the prime factors of m_N have been passed.

Let j index the first true prime exceeding R_N. By Bertrand, p_j=O(R_N), j=O(R_N); the true prefix is preserved. Let H be its largest half-gap and R_s its successive right-diagonal half-gap heights from depth zero up. H<=p_j/2, and every height R_s<=H by monotonicity of maximum under absolute difference. Thus S=sum_s R_s<=jH=O(R_N²)=o(L).

At rank j+1 choose the smallest x>=p_j+2(S+A_N) with the true ranked residue mod m_N and the wheel test. This x exists within an extra J_N and is beyond the excluded labels. The new normalized half-gap B=(x-p_j)/2 is >=S+A_N and <=S+A_N+J_N/2=o(L). The successive folds subtract every R_s without crossing zero, so the exact half-gap apex at depth j is B-S>=A_N. The corresponding prime-2 wall must fail if it was previously binary and A_N>=2: in that case |1-2(B-S)|>1. Appending more entries cannot remove that already determined apex.

Now set j+1 as the first new anchor and use the actual prescribed macroscopic anchors plus N. For each consecutive bounded pair l<r of anchors with endpoints a,z, put D=(z-a)/(r-l). Since the initial anchor rank and value are o(N) and o(L) respectively, and the fixed alpha_i's have positive spacings, the prime number theorem gives D=(1+o(1))L on each segment. At each interior rank i choose the first candidate with the true named residue and wheel test at or above the linear target a+(i-l)D. It is within [target,target+J_N]. These intervals are disjoint and strictly ordered for large N since D>J_N; the chosen points also remain strictly inside their endpoint segment. Therefore all gaps are D+O(J_N)=(1+o(1))L, including boundaries where the exact anchor has error zero. Each true prefix gap and the anomalous gap was o(L), proving the bound. No conjectural prime-gap hypothesis is used for the true initial tiny prefix. Finite fixed pins/exclusions were included in R_N and no prescribed macroscopic anchor is overwritten (j=o(N)).

For example choose m_N=lcm(1,...,floor(a log log N)) made even, with 0<a<1, so m_N=(log N)^(a+o(1)), and c_N=(log N)^b for any 0<b<(1-a)/2. All named residues modulo **every integer up to a log log N** are then retained, as well as the larger growing prime wheel and the cap. A fixed m_N allows every c_N=o(sqrt(log N)). One can choose A_N=floor(L^(1/3)) or simply 2. This quantifies the gap between complete congruence information at growing small moduli and true adjacency.

## 3. Explicit limitation and arithmetic next target

This settles neither the Cramér prime-gap conjecture nor Gilbreath. The violation is at an early, growing index j=O(R_N). Its size is o(log N) but may exceed log²(q_j); later interpolated gaps are also priced in log N, not their own log(q_i). A global maximum-gap test at the terminal height, even if asymptotically as strong as possible, is insufficient with these rank labels, anchors and wheel. A proof using local interval caps relative to the starting position, or genuine prime adjacency, is outside this countermodel. At any fixed positive fractional range of N the gap cap here is already O(log(q_i)). Extending the obstruction to a uniform local cap at the early failing cone remains a separate task.

## 4. Three older constructions become operational

* [Pinned right-edge last-coordinate collar](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/gilbreath-pinned-prefix-exact-last-coordinate-collar.md) supplies the exact S threshold, not a generic large-gap sufficient condition. Here S is the half-gap edge, and the spike costs only o(log N) at the terminal scale.
* [Common proximity chart for unknown wheel phases with crossing spans](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/gilbreath_unknown_wheel_phases_common_proximity_chart_crossing_spans_20261214.md) retains fixed residue fibers inside a common reference chart. Our reference is piecewise affine with separation larger than its Jacobsthal rounding width, so independent per-rank choices are now genuinely feasible, unlike tight crossing constraints.
* [Growing parity staircase and robust cap heights](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/gilbreath-fixed-parity-growing-staircase-robust-heights.md) distinguishes a fixed phase/gap box from an anchored binary edge certified by integer values. The constructed apex proves that the global cap cannot automatically initialize such an edge from coarse data; it does not contradict the actual fixed-prefix finite certificate.

## 5. Concrete finite replay

For finite scales, nearest rather than forward-only rounding improves errors. The code checks 72 parameter combinations N in {10000,50000,200000,1000000}, cutoff c in {3,5,7,11,13,17}, modulus in {4,6,12}, and macro anchors at quarter, half and three-quarter ranks. The 53 successful runs (19 fail the chosen finite interpolation, not a theorem failure) verify monotonicity, every ranked residue, wheel, all anchors, target apex and maximum. At N=1000000, c=17,m=6 the planted half-gap apex is 2 and all full gaps <=44 (average 15.485914); at c=7,m=12 it is 5 with max full gap46. The numerical cap is not asymptotically sharp at these finite sizes. The all-large theorem is the separation argument in §2, not extrapolation.

```js
const M=18000000,F=new Uint8Array(M+1),ps=[];for(let p=2;p*p<=M;p++)if(!F[p])for(let j=p*p;j<=M;j+=p)F[j]=1;for(let x=3;x<=M;x+=2)if(!F[x])ps.push(x);
const mod=(a,m)=>(a%m+m)%m;
function diag(P){let d=[];for(let i=1;i<P.length;i++){let a=(P[i]-P[i-1])/2,next=[a];for(let r=0;r<d.length;r++){a=Math.abs(a-d[r]);next.push(a)}d=next}return d}
function test(N,c,m,j,A,fracs){const wheel=ps.filter(p=>p<=c),allow=x=>x>c&&wheel.every(p=>x%p!==0);while(ps[j]<=Math.max(c,m))j++;let q=ps.slice(0,j+1),d=diag(q),S=d.reduce((a,b)=>a+b,0);function up(target,i,start){let y=Math.max(Math.ceil(target),start+1);y+=mod(ps[i]-y,m);for(let k=0;k<256;k++,y+=m)if(allow(y))return y;throw Error("wheel wait")}
let x=up(ps[j]+2*(S+A),j+1,ps[j]);q.push(x);let apex=diag(q).at(-1);if(apex<A)throw Error("spike");let anchors=[j+1,...fracs.map(a=>Math.floor(a*N)).filter(i=>i>j+1&&i<N),N];for(let b=0;b+1<anchors.length;b++){let l=anchors[b],r=anchors[b+1],a=q[l],z=ps[r],D=z-a;for(let i=l+1;i<r;i++){let target=a+D*(i-l)/(r-l),prev=q.at(-1),y=up(target,i,prev);let low=Math.floor(target);low-=mod(low-ps[i],m);for(let k=0;k<256&&low>prev&&!allow(low);k++)low-=m;if(low>prev&&allow(low)&&target-low<=y-target)y=low;if(y<=prev||y>=z)return null;q.push(y)}if(z<=q.at(-1))return null;q.push(z)}if(q.length!==N+1||q[N]!==ps[N])throw Error("end");let max=0,maxTail=0;for(let i=1;i<=N;i++){if(q[i]%m!==ps[i]%m||q[i]<=q[i-1]||(i>j&&!allow(q[i])))throw Error("constraints");max=Math.max(max,q[i]-q[i-1]);if(i>j+1)maxTail=Math.max(maxTail,q[i]-q[i-1])}return {N,c,m,j,A,S,spike:q[j+1]-q[j],apex,max,maxTail,avg:(q[N]-3)/N,ratio:max/((q[N]-3)/N)}}
let r=[];for(let N of [10000,50000,200000,1000000])for(let c of [3,5,7,11,13,17])for(let m of [4,6,12]){let j=Math.max(2,ps.findIndex(x=>x>c));let z=test(N,c,m,j,2,[.25,.5,.75]);if(z)r.push(z)}return r;
```
