# Sharp absolute strong-tournament packing envelope deficit at evaluation 2

**Theorem.** Let T be a strong tournament, N its number of actual directed odd cycles, d≥2 its maximum disjoint odd-cycle pack size, and H(T)=I_T(2), where I_T is the odd-cycle packing polynomial. For N=dq+r, 0≤r<d, set B(N,d)=(1+2q)^(d−r)(3+2q)^r. Among every strong tournament of packing degree d, at arbitrary order, the minimum absolute deficit B(N,d)−H(T) is
```
B(N₀,d)−Tr_(3d),   N₀=floor((3d−1)²/4),
Tr₀=Tr₁=Tr₂=1,    Tr_n=Tr_(n−1)+Tr_(n−2)+Tr_(n−3) (n≥3).
```
It is attained uniquely up to isomorphism by the path tournament on 3d sites: consecutive arcs forward, every other arc backward. In particular minima for d=2,3,4,5,6 are 32,1468,64372,3691076,244115344. This is an absolute-gap theorem; neither a relative-gap minimization nor a Hamilton-value coverage theorem is claimed.

## Setup, old results and physical extremizer
Use the balanced clique-envelope theorem from [width/depth envelope](https://github.com/eliottcassidy2000/each-problem/commit/3140efeeb27714f96dd8ed230d56c401d9635c01). Let E_j(M,d) be the elementary symmetric polynomial of d balanced integer parts summing to M (zero parts allowed). Then B(M,d)=Σ2^j E_j(M,d). The compatibility graph has clique number d; its j-cliques are actual j-packs.

Moon's 1966 [On subtournaments of a tournament, theorem 2 and corollary 2.1](https://doi.org/10.4153/CMB-1966-038-7) gives at least n−k+1 k-cycles in a strong tournament on n sites. The proof uses a strong (n−1)-set and one k-cycle through its omitted site, via vertex-pancyclicity. Las Vergnas (1975, *Sur le nombre de circuits dans un tournoi fortement connexe*, CERO 17, 261–265) strengthens this by one for each 4≤k≤n−1 unless the tournament is the path tournament Q_n; see the reproduced theorem and its generalization in [Meierling, Local Tournaments and In-Tournaments, Cor. 7.13](https://publications.rwth-aachen.de/record/62595/files/Meierling_Dirk.pdf?version=1#page=134). In particular, summing over odd k,
N≥floor((n−1)²/4), with an extra floor((n−4)/2) for every nonpath tournament at n≥6.
Since n≥3d, N≥N₀. Every noncandidate (n,T) satisfies N≥N₀+floor((3d−4)/2): if n≥3d+1, the increase of the first term alone is at least floor(3d/2); if n=3d but not Q_n, use the extra count.

In Q_n the only strongly connected subsets of size≥3 are contiguous intervals. A gap separates the chosen sites by a uniform backwards cut, and on an interval the Hamilton cycle is forced from its least site along consecutive forward arcs. Thus each interval supports one actual cycle; odd intervals count to floor((n−1)²/4), and disjoint triples realize floor(n/3). At z=2 the interval packing renewal is I_n=I_(n−1)+2 Σ_{odd k≥3,k≤n} I_(n−k), I₀=1. Its generating function is (1−x²)/(1−x−x²−x³), giving the claimed tribonacci sequence (initial values directly; recurrence from n=3). Therefore Q_(3d) attains the proposed gap.

This sharpens the [long-cycle envelope](https://github.com/eliottcassidy2000/math/commit/5cde5ab6554a62312164407d93da3e924f1e08ed). Older physical lenses: March [S71f Ω packing synthesis](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/omega_packing_synthesis.md), [universal cycle register](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/chanpak_odd_cycle_size_fibres_20261209/README.md), [triangle-budget repair](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/triangular_backbone_chanpak_20261116/CORE.md). The physical-deletion ledger and count of actual cyclic embeddings are both essential. Merely optimizing unmarked clique graphs would give zero deficit.

## Monotone scalar lower certificate
For j≥2, no odd cycle of length exceeding n−3(j−1) belongs to a j-pack. The minimum number of such cycles using Moon's bound is L_j(n)=Σ_{0≤s<3(j−1), n−s odd}(s+1). With m=3(j−1), minimizing over the two parities gives L_j=floor(m²/4): the sums of alternating odd/even weights are h² and h(h+1) if m=2h, and h(h+1) and (h+1)² if m=2h+1. Removing these cycle vertices leaves all j-packs, indeed a d-pack remains. By the balanced clique coefficient bound,
a_j(T)≤E_j(N−L_j,d).
Consequently deficit ≥D(N,d)=Σ_{j=2}^d 2^j [E_j(N,d)−E_j(N−L_j,d)].

**Monotonicity:** E_j(M+1,d)−E_j(M,d) is E_(j−1) of the other d−1 parts when the smallest part grows. As M increases, their sorted sizes increase coordinatewise (at the wrap of the balanced remainder they stay unchanged). Thus these increments are nondecreasing, and each E_j(N,d)−E_j(N−L_j,d) is nondecreasing in N. All evaluations here have nonnegative arguments. It suffices to compare D at the smallest eligible N; no unbounded enumeration of boards or cycle counts remains.

## Explicit proof for d≥100
In fact D(N₀+1,d)>B(N₀,d), a stronger result than required. Write N=N₀+1, q₀=floor(N₀/d), qmax=ceil(N/d), B₀=B(N₀,d). Bounds q₀≥9d/4−5/2, qmax≤9d/4 imply B₀≥(1+2q₀)^d≥(4d)^d and 1+2qmax≤5d. Let U=1+2N+Σ_{j≥2}2^j E_j(N−L_j,d), so D=B(N,d)−U. For j≤d/2, bounding each E_j by binom(d,j) qmax^j, their total contribution divided by B₀ is ≤2^d(5d)^(d/2)/(4d)^d=(sqrt(5)/(2sqrt(d)))^d. This includes j=0,1.

For j>d/2, L_j≥9d²/16−9d/4+2. Thus ceil((N−L_j)/d)≤27d/16+7/4. Set q'=27d/16+7/4, bounding all these terms by Σ binom(d,j)(2q')^j≤(1+2q')^d. Their ratio to B₀ is ≤[(27d/8+9/2)/(9d/2−4)]^d≤(4/5)^d for d≥100. Hence U/B₀≤(sqrt(5)/(2sqrt(d)))^d+(4/5)^d <1/(3d) for d≥100 (both terms times d decrease there, and the endpoint bound is strict). But B(N₀+1,d)/B₀=1+2/(1+2q₀)>1+1/(3d). This gives strict D>B₀, and monotonicity excludes every larger N. The path candidate has strictly smaller deficit than B₀.

## Finite exact certificate d=3…99
Check D(N₀+floor((3d−4)/2),d)>B(N₀,d)−Tr_(3d) using only integer operations. The following independent replay uses elementary symmetric coefficients directly; all 97 comparisons pass.
```javascript
function B(N,d){let q=Math.floor(N/d),r=N%d;return BigInt(1+2*q)**BigInt(d-r)*BigInt(3+2*q)**BigInt(r)}
function E(N,d,j){let q=Math.floor(N/d),r=N%d,a=Array(j+1).fill(0n);a[0]=1n;for(let i=0;i<d;i++)for(let k=Math.min(i+1,j);k>=1;k--)a[k]+=BigInt(q+(i<r))*a[k-1];return a[j]}
function chain(n){let a=[1n];for(let i=1;i<=n;i++){a[i]=a[i-1];for(let k=3;k<=i;k+=2)a[i]+=2n*a[i-k]}return a[n]}
function minL(j){return Math.floor(9*(j-1)**2/4)}
function lower(N,d){let U=1n+2n*BigInt(N);for(let j=2;j<=d;j++)U+=2n**BigInt(j)*E(N-minL(j),d,j);return B(N,d)-U}
let failed=[];for(let d=3;d<=99;d++){let n=3*d,N0=Math.floor((n-1)**2/4),N=N0+Math.max(1,Math.floor((n-4)/2));let gap=B(N0,d)-chain(n),low=lower(N,d);if(low<=gap)failed.push([d,N0,N,String(low),String(gap)]);if(d<=8)console.log({d,N0,N,gap:String(gap),low:String(low)})}console.log({failed})
```
For d=2: n=6, N₀=6, candidate B=49 and H=17. Every nonpath has N≥7. The two-pack consists of complementary triangles; each triangle has at most one complement, and there are at least two actual 5-cycles. Hence a₂≤floor((N−2)/2). This gives deficit at N≥7 at least B(N,2)−1−2N−4floor((N−2)/2), which is 40 at N=7 and strictly increases thereafter. For n=7, N≥9 and parity gives L₂(7)=4; at N=9 the lower deficit is 99−1−18−4E₂(5,2)=56, increasing thereafter. For n≥8, N≥12 and parity-independent L₂=2 yields D(12,2)>32. Thus only Q_6 minimizes. An exact board census separately confirms: all 32,768 labeled six-site orientations, 720 labeled winners (one class), N=6,a₂=1, minimum 32.

```javascript
function replay6(){let n=6,E=[],ix=Array.from({length:n},()=>Array(n));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j])}let M=1<<E.length,full=M-1,C=new Uint16Array(M),tri=Array.from({length:M},()=>[]);function plant(seq,mask){let w=0,b=0;for(let i=0;i<seq.length;i++){let x=seq[i],y=seq[(i+1)%seq.length],k=ix[x][y];w|=1<<k;if(x<y)b|=1<<k}let f=full^w;for(let v=f;;v=(v-1)&f){let t=b|v;C[t]++;if(seq.length===3)tri[t].push(mask);if(!v)break}}
for(let mask=1;mask<1<<n;mask++){let a=Array.from({length:n},(_,i)=>i).filter(i=>mask>>i&1);if(a.length!==3&&a.length!==5)continue;function perm(k){if(k===a.length){plant(a,mask);return}for(let i=k;i<a.length;i++){[a[i],a[k]]=[a[k],a[i]];perm(k+1);[a[i],a[k]]=[a[k],a[i]]}}perm(1)}
let hist={},min=Infinity,winner=[];for(let b=0;b<M;b++){let reach=1;for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(reach>>i&1)for(let j=0;j<n;j++)if(i!==j&&((b>>ix[i][j]&1)===(i<j?1:0)))reach|=1<<j;if(reach!==63)continue;reach=1;for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(reach>>i&1)for(let j=0;j<n;j++)if(i!==j&&((b>>ix[i][j]&1)===(i<j?0:1)))reach|=1<<j;if(reach!==63)continue;let a2=tri[b].reduce((v,m)=>v+(tri[b].includes(63^m)?1:0),0)/2;if(!a2)continue;let N=C[b],q=Math.floor(N/2),r=N%2,D=(1+2*q)*(1+2*(q+r))-1-2*N-4*a2;hist[D]=(hist[D]||0)+1;if(D<min){min=D;winner=[]}if(D===min)winner.push([b,N,a2])}return {hist,min,winners:winner.length,sample:winner.slice(0,3)}}
console.log(replay6())
```

## Boundary
The optimization permits arbitrarily many sites at each d, and is sharp at evaluation 2. It does not settle relative deficit, the extremizer at other fugacities (the large-degree proof adapts for fixed positive z), or any general statement on attainable prime Hamilton counts.
