# The exact price of a rotation-equivariant Rule 30 repair

A permutation of the labeled n-ring that commutes with rotation can remain optimal at every time horizon. The exact minimum number of changed assignments for such a permutation is

    E_n = 1 + Σ_{j=0}^{v2(n)} B_(n/2^j),

where B_d counts the missing **mixed** labeled rows of width d. In the [signed tiling formula](https://github.com/eliottcassidy2000/math/blob/fa5219b95dd43de475a06a5c0001e83ee49b6bfc/05-knowledge/results/euclid_rule30_ring_inverse_signed_tilings_exact_fibers_20261212.md), B_d=(S_d−1)/2 and S starts 1,1,7 and satisfies S_d=S_(d−1)+2S_(d−3). This prices spatial symmetry exactly, improving the overhead estimate in [Littlewood's radius-two global repair](https://github.com/eliottcassidy2000/math/blob/a1c8ed38d0836914a0f129edfe15a890e4a62f2b/05-knowledge/results/littlewood_rule30_near_permutation_radius_two_20261212.md). An equivariant repair is still a global rule, not a new local cellular automaton.

## General equivariant height matching

Let a finite group G act on X and let F:X→X be equivariant. Retain as eligible only arrows x→F(x) with equal stabilizers G_x=G_(F(x)); call this partial map H. Equivariance already forces inclusion of stabilizers, and every equivariant permutation preserves them exactly. Thus agreement with any equivariant permutation can trace only H arrows.

Each eligible arrow extends over its input orbit to an equivariant bijection onto the image orbit. For each orbit in im H, retain one incoming eligible orbit with maximal backward H-height. The height is constant on each orbit. These retained arrows form a partial equivariant bijection. Complete it by pairing leftover source and target orbits of each orbit type. There are equal numbers left for each type because a retained orbit uses one on each side; conjugate stabilizers give isomorphic G-sets. This changes exactly |X|−|im H| assignments, the minimum because no output outside im H can be reached by an unchanged assignment.

This is the stabilizer-preserving version of [Riemann's height matching](https://github.com/eliottcassidy2000/math/blob/9eb09a54a5021f5e8cb91e5c741633b0f12b8244/05-knowledge/results/riemann_rule30_optimal_repair_all_horizons_height_matching_20261212.md). For every h, the endpoints of length-h paths of agreement are exactly im H^h: each endpoint there has a retained predecessor of height at least h−1, and induction gives the path. Conversely no agreeing path can leave H, and a permutation maps agreeing starting points injectively to endpoints. Hence the best simultaneous probability from uniform X is |im H^h|/|X|. It is not in general |im F^h|/|X| once equivariance is imposed.

## Rule 30 and the dyadic surcharge

For rotations, stabilizer equality is equality of least spatial period. Let b_d be the number of primitive labeled mixed rows of width d with a negative return. By [the period-lift dictionary](https://github.com/eliottcassidy2000/math/blob/777b0d0a1d64015f6800a9bbeda8270f5e06bcac/05-knowledge/results/riemann_rule30_necklace_inverses_exact_spatial_period_lifts_20261212.md), these rows have an inverse of least period 2d, never d. Every other primitive mixed row has a same-period inverse. Of the constants, all-zero has a constant predecessor and all-one has none. Each primitive labeled row of length d repeats to one labeled width-n row when d divides n. Thus

    E_n = 1 + Σ_{d|n} b_d.

A negative primitive mixed block remains missing exactly on odd repetitions, so B_m=Σ_{d|m, m/d odd} b_d. Partition the divisors by the power of two in the repetition count to get the displayed formula. In particular, relative to the ordinary minimum D_n = B_n + 1_(3 does not divide n), the exact surcharge is

    E_n−D_n = 1_(3 divides n) + Σ_{j=1}^{v2(n)} B_(n/2^j).

For odd widths it is just zero or one. For even widths it is asymptotic to ρ^(n/2)/2, with ρ the positive root of ρ³−ρ²−2. This is smaller than an overhead on the scale of n·2^(n/2).

## Hamming costs: a forced global edit and small primitive repairs

No equivariant repair can have uniform radius less than n: the two rotation-fixed input rows must map to the two constant output rows, and Rule 30 sends both constants to zero. One of them necessarily changes all n bits. Separate that forced edit. In any minimum-edit equivariant repair, a changed source of period d must change at least n/d output bits, since both old and repaired outputs have periods dividing d.

For every prime ring width this lower bound on the **sum** is sharp: n+B_n. At prime width d≥5 every nonempty tile support is primitive (a period-one mask of starts is excluded by separation three), so choose a marked start on a canonical rotation of each support. Toggling that start gives a rotation-equivariant one-bit matching of positive and negative primitive rows. No strict period drop feeds a primitive layer at such d. At d=3 one pair of period-three necklaces suffices: the period-three orbit that maps to all-one is rerouted to the 110 orbit by one bit at a representative and then rotated. At d=2 there is no nonconstant repair needed.

More generally, an exact matching check achieves the lower sum

    n + Σ_{d|n, d>1} (n/d) b_d

for every n≤21. For each primitive layer use one retained incoming orbit per same-period output, then match surplus source orbits to missing target orbits by flipping one bit in the length-d fundamental word and allowing rotation. The pairing is independent of which same-period input remains, since the two candidates have the same old output; choosing deepest retained inputs can therefore attain the simultaneous horizon optimum too. The radius-one assertion for **every composite** fundamental period remains open in this note.

## Replay

The first loop directly constructs the equivariant height repair, checks its assignment count and compares every reachable horizon through stabilization for n≤12. The second checks the one-bit matching layer by layer through d=21.

```js

const f=(a,b,c)=>a^(b|c);
function ca(x,n){let y=0;for(let i=0;i<n;i++)y|=f(x>>((i+n-1)%n)&1,x>>i&1,x>>((i+1)%n)&1)<<i;return y;}
function match(n,R){
 const N=1<<n, rot=x=>((x<<1)&(N-1))|(x>>(n-1)), C=new Uint32Array(N), D=new Uint8Array(N);
 for(let x=0;x<N;x++){let a=x,d=0,z=x;do{a=Math.min(a,z);z=rot(z);d++;}while(z!==x);C[x]=a;D[x]=d;}
 let sources=[], targets=[], keep=new Set;
 for(let x=0;x<N;x++)if(C[x]===x&&D[x]===n){const y=ca(x,n),k=C[y];if(D[y]===n&&!keep.has(k))keep.add(k);else sources.push(y);}
 for(let x=0;x<N;x++)if(C[x]===x&&D[x]===n&&!keep.has(x))targets.push(x);
 if(sources.length!==targets.length)throw Error("balance");
 const ids=new Map(targets.map((x,i)=>[x,i]));
 const shifts=[];
 for(let lim=1;lim<=R;lim++){function go(i,m,h){if(h===lim){shifts.push(m);return;}for(let j=i;j<n;j++)go(j+1,m|1<<j,h+1);}go(0,0,0);}
 const T=sources.map(y=>[...new Set(shifts.map(m=>ids.get(C[y^m])).filter(x=>x!==undefined))]),p=new Int32Array(targets.length).fill(-1),seen=new Int32Array(targets.length);let now=0;
 function go(i){for(const j of T[i])if(seen[j]!==now){seen[j]=now;if(p[j]===-1||go(p[j])){p[j]=i;return true;}}return false;}
 let m=0;for(let i=0;i<sources.length;i++){now++;if(go(i))m++;}
 return [n,R,m,targets.length,sources.filter(y=>D[y]<n).length];
}

function certify(n){
 const N=1<<n,R=x=>((x<<1)&(N-1))|(x>>(n-1)),F=Array.from({length:N},(_,x)=>ca(x,n)), C=[], D=[];
 for(let x=0;x<N;x++){let a=x,y=x,d=0;do{a=Math.min(a,y);y=R(y);d++;}while(y!==x);C[x]=a;D[x]=d;}
 const eligible=F.map((y,x)=>D[y]===D[x]?y:-1);
 const H=new Int32Array(N);let V=new Set(F.map((_,i)=>i)),h=0,S;
 for(;;){S=new Set([...V].map(x=>eligible[x]).filter(y=>y>=0));if(S.size===V.size){for(const y of S)H[y]=N+1;break;}h++;for(const y of S)H[y]=h;V=S;}
 const groups=new Map(), best=new Map(), P=new Int32Array(N).fill(-1);
 for(let x=0;x<N;x++)if(C[x]===x){
  let a=groups.get(D[x]);if(!a)groups.set(D[x],a=[[],[]]);a[0].push(x);a[1].push(x);
  if(eligible[x]<0)continue;const y=C[F[x]], p=best.get(y);if(p===undefined||H[x]>H[p])best.set(y,x);
 }
 function set(x,y){for(let i=0;i<D[x];i++){P[x]=y;x=R(x);y=R(y);}}
 const assigned=new Set(best.values());
 for(const [y,x] of best)set(x,F[x]);
 for(const [_,[xs,ys]] of groups){const U=xs.filter(x=>!assigned.has(x)),W=ys.filter(y=>!best.has(y));if(U.length!==W.length)throw Error("balance");U.forEach((x,i)=>set(x,W[i]));}
 if(new Set(P).size!==N||P.some((y,x)=>P[R(x)]!==R(y)))throw Error("not equivariant");
 let sn=[3,1,1,7];for(let d=4;d<=n;d++)sn[d]=sn[d-1]+2*sn[d-3];let E=1;
 for(let m=n;;m>>=1){E+=(sn[m]-1)/2;if(m&1)break;}
 if(P.reduce((s,y,x)=>s+(y!==F[x]),0)!==E)throw Error("edit formula");
 const G=F.map((y,x)=>P[x]===y?y:-1);
 let A=new Set(F.map((_,i)=>i)),B=new Set(A),h1=0;
 for(;;){const AA=new Set([...A].map(x=>eligible[x]).filter(y=>y>=0)), BB=new Set([...B].map(x=>G[x]).filter(y=>y>=0));h1++;
 if(AA.size!==BB.size||[...AA].some(x=>!BB.has(x)))throw Error("horizon");
 if(AA.size===A.size)break;A=AA;B=BB;
 }
 return [n,E,h1];
}
for(let n=1;n<=12;n++)console.log(certify(n));
for(let d=1;d<=21;d++){
 const z=match(d,1);if(z[2]!==z[3])throw Error("radius-one primitive layer");
 console.log(z);
}

```
