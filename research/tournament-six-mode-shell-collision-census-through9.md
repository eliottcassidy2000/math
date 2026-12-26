# Six-mode renewable tournament shell collisions through all core orders 1–9

The single-marked-flip renewable gap test has a gap-six W11 founder. Moving to different port charts gives gap four already at W5, independently also found by Hadamard. This note extends the full six-mode collision bank to **all odd and even core orders through 9**, including cross-order collisions. No +2 rail was found in that finite range.

For a self-converse core W with a specified anti-involution τ, attach port pair a,b, τ(a)=b, initial a→b. Let I be incoming-to-a contacts, J=τ(W\I) incoming-to-b. Add t≥1 nested source/sink layers: each new source x beats all core sites, each new sink y loses to them, x→y; the two ports beat x and lose to y. The full board is strong because x→W→y→a,b→x, and self-converse with τ(x)=y. The old ports can be chosen independently for two compared charts, rather than requiring precisely one flipped arc between the charts.

All Hamilton counts are **exactly** the six-term expression
    H_t = c_0 + c_1 2^t + c_2 3^t + c_3 4^t + c_4 6^t + c_5 9^t.
Deleting the two ports leaves three ordered segments; the nonempty occupancy masks of the t source sites and t sink sites each have 7 possibilities. For j occupied segments, the number of allocations is F_1=1, F_2=2^t−2, F_3=3^t−3·2^t+3. Within each segment source and sink chains have forced order. A coefficient compiler tabulates the 49 occupancy pairs by (i) the three empty-W segment bits, (ii) four actual W endpoint cross indicators, and (iii) the arc orientation between the ports. Each endpoint tuple is the terminal site of W segment 0, initial and terminal sites of segment 1, initial site of segment 2, with sentinel for empty segment. Multiplying the occupancy terms produces the six basis functions. Compute all four-endpoint multiplicities once per W by prefix/suffix endpoint DP and middle start/end DP over every ordered W partition. Then substitute I bits and J's anti-complement. Each row is a Boolean polynomial of degree at most four per port order. Precompile its subset Möbius coefficients independent of W; one subset zeta transform evaluates every I simultaneously. This is the actual endpoint tensor, not evaluation at guessed shell heights.

## Exact complete finite census

Quotient the fixed anti-involution labels by its centralizer (arbitrary pair permutation and each pair's swap, keeping an odd fixed site). To generate all orbit representatives recursively, delete one pair, relabel the smaller W to its unique retained orbit representative, and restore all 2^(n−1) contacts of the new pair. Mark the whole centralizer orbit of each generated board; the exact labeled coverage agrees with 2^(m²) for even n=2m, 2^(m²+m) for odd n=2m+1. Fix port a→b in the comparison: switching ports replaces I by J, so both directions are included.

|Core n|Centralizer representatives|Port settings|Distinct growing five-coefficient groups|Least nonzero constant gap within a group|
|---:|---:|---:|---:|---:|
|1|1|2|2|none|
|2|1|4|4|none|
|3|2|16|16|none|
|4|2|32|32|none|
|5|8|256|252|4|
|6|12|768|666|4|
|7|88|11264|10882|4|
|8|176|45056|43510|4|
|9|2752|1409024|1397940|4|

Total 1,466,422 representative port settings. At n9 the leading coefficient (twice the ordered 3-cover count, with empty covers allowed) yields 2517 groups of cores, max membership four. Only five distinct nearest constant pairs of gap four occur across the growing groups, all from the same W within each pair. No cross-core gap-two collision. Across different core sizes ≤9, there is exactly one overlapping leading coefficient, 85050, between a W8 and W9; these two cores have no matching growing coefficient vector even before comparing constants.

The original W11 gap-six witness [1466,392,1971,132,138,1946,1983,0,152,1435,410] gives exactly 752 growing groups among its 2048 I settings and minimum constant gap 6 (two groups). Its full straight W13 s=0 extension sweep was independently reproduced: 4096 complement extensions, 16,777,216 mate-reduced settings, 320 nonzero zero-load settings in just four cores, minimum absolute proper quadratic contrast 6 (48 settings). This narrow sweep does not rule out other W13 cores. It is superseded as a best constructive gap by the different-port collision.

## Strong renewable gap-four examples, odd and even

For W5=[20,25,2,5,12], τ fixes 0 and swaps (1,2),(3,4), incoming masks I=23,15 yield the respective coefficients
    (521,−1672,600,2065,−2340,954)
    (525,−1672,600,2065,−2340,954).
Shell depths 1,2,3 give 1783/1787, 25307/25311, 325531/325535, independently reproduced by direct full-H DP. This is Hadamard's gap-four pair up to relabeling.

A distinct **even-order** rail: W6=[52,5,48,7,10,26], τ=(01)(23)(45), I=19,28. Coefficients
    (2051,−7330,3132,8759,−10592,4554)
    (2055,−7330,3132,8759,−10592,4554).
Depths 1,2,3 give 9257/9261, 128625/128629, 1620545/1620549, independently checked by full DP. Thus both parity rails have constant gap four at every positive depth.

The W9 nearest pairs' exact receipts:
```json
[{"a":{"W":[330,8,491,0,495,395,42,75,202],"I":268,"coef":[4343,-31744,22392,76744,-142560,77274]},"b":{"W":[330,8,491,0,495,395,42,75,202],"I":140,"coef":[4339,-31744,22392,76744,-142560,77274]},"d":4},{"a":{"W":[330,8,491,0,495,395,42,75,202],"I":276,"coef":[38367,-160116,87624,194986,-238680,77274]},"b":{"W":[330,8,491,0,495,395,42,75,202],"I":148,"coef":[38363,-160116,87624,194986,-238680,77274]},"d":4},{"a":{"W":[330,8,491,0,495,395,42,75,202],"I":363,"coef":[521,-6688,5400,33040,-84240,77274]},"b":{"W":[330,8,491,0,495,395,42,75,202],"I":235,"coef":[525,-6688,5400,33040,-84240,77274]},"d":4},{"a":{"W":[330,8,491,0,495,395,42,75,202],"I":371,"coef":[13561,-69552,43080,117226,-180360,77274]},"b":{"W":[330,8,491,0,495,395,42,75,202],"I":243,"coef":[13565,-69552,43080,117226,-180360,77274]},"d":4},{"a":{"W":[330,376,259,356,269,277,308,127,128],"I":87,"coef":[146787,-600100,309576,795119,-1096980,489426]},"b":{"W":[330,376,259,356,269,277,308,127,128],"I":47,"coef":[146791,-600100,309576,795119,-1096980,489426]},"d":4}]
```
In all sizes here, coefficient arithmetic is exact in Float64 (the entire sum of ordered three-cover counts times occupancy weights is far below 2^53). No claim of gap four as a global lower bound or of a twin-prime pair.

## Exact obstruction to repairing a zero-load failure by uniform shell type changes

Allow arbitrary symmetric contacts of the new source x to ports, A=1[x→a], B=1[x→b]; mirror determines sink-to-a=1−B and sink-to-b=1−A. Define p(S), q(S) as prefix-into-port endpoint counts (p(∅)=q(∅)=1), h(S)=H(W[S]) (h(∅)=1), r=p(W)−q(W), Mp=Σp(S)h(W\S), Mq similarly, s=Mp−Mq, Z=Σh(S)h(W\S), and Δ=H_(b→a)−H_(a→b). Write d=A−B. Splitting by new-source/new-sink membership gives the exact general recurrence
    r'=d h(W),
    s'=2s+d(2Z+h(W)),
    Δ'=Δ+2[(B−1)q(W)−(A−1)p(W)]
          +2[(1−A)Mq−(1−B)Mp]−dZ.
For s', the two subsets without y contribute 2s except the empty-W set with x alone, which adds d h(W); the two subsets containing y contribute 2dZ. For Δ', cases neither/both give the two cross terms in Mp,Mq, source-only/source-only gives the old Δ with two altered empty terms, sink-only/sink-only gives −dZ.

By Rédei, h(W) is odd. Every split shell d=±1 consequently makes s' odd and nonzero, while a coherent shell merely doubles s. Therefore a finite shell-type sequence can achieve s'=0 **only if s started at zero and every shell used is coherent**. Coherent (0,0) recovers the strong Δ'=Δ+2r−2s, and coherent (1,1) gives Δ'=Δ, r'=0. The latter alone can leave the board nonstrong, but a subsequent coherent strong shell fixes strength. At s=0, uniform coherent shells offer exactly two possible eventual constant differences Δ and Δ+2r according to the first type, and no further change is possible. This is a real obstruction to trying arbitrary strings of the four shell types as a zero-load repair. Direct check: 8320 old cores/port/type transitions (all fixed-involution W3 and W5, all masks) satisfy all three equations. The broader different-port six-mode comparison escapes this specific grammar restriction but still has no +2 witness through size9.

## Replay compiler

```js

function tensor(W,tau){
 const n=W.length,N=1<<n,M=N-1,d=n+1,idx=new Uint8Array(N),tr=new Uint16Array(N);
 for(let i=0;i<n;i++)idx[1<<i]=i;
 for(let s=1;s<N;s++){let b=s&-s;tr[s]=tr[s^b]|1<<tau[idx[b]]}
 // middle endpoints named, indexed subset, start, end
 const E=new Float64Array(N*n),D=new Float64Array(N*n*n);
 for(let i=0;i<n;i++)D[(1<<i)*n*n+i*n+i]=1;
 for(let s=1;s<N;s++){let z=s;while(z){let bj=z&-z;z^=bj;let j=idx[bj],r=s;while(r){let bi=r&-r;r^=bi;let i=idx[bi],v=D[s*n*n+j*n+i];if(!v)continue;E[s*n+i]+=v;let x=W[i]&~s;while(x){let b=x&-x;x^=b;D[(s|b)*n*n+j*n+idx[b]]+=v}}}}
 const ends=[],starts=[],mid=[];
 for(let s=0;s<N;s++){if(!s){ends.push([[n,1]]);starts.push([[n,1]]);mid.push([[n,n,1]]);continue}
 let e=[],a=[],m=[],r=s;while(r){let b=r&-r;r^=b;let i=idx[b],v=E[s*n+i],z=E[tr[s]*n+tau[i]];if(v)e.push([i,v]);if(z)a.push([i,z]);let q=s;while(q){let c=q&-q;q^=c;let j=idx[c],w=D[s*n*n+i*n+j];if(w)m.push([i,j,w])}}ends.push(e);starts.push(a);mid.push(m)}
 const T=new Float64Array(d**4);
 for(let s1=0;s1<N;s1++){let rest=M^s1;for(let s0=rest;;s0=(s0-1)&rest){let s2=rest^s0;for(let [i,e] of ends[s0])for(let [j,k,m] of mid[s1]){let off=((i*d+j)*d+k)*d,em=e*m;for(let [l,a] of starts[s2])T[off+l]+=em*a}if(!s0)break}}
 return T
}
function compiler(tau){const n=tau.length,N=1<<n,d=n+1;
 const bases=[1,2,3,4,6,9],F=[null,[1,0,0],[-2,1,0],[3,-3,1]],ps=[0,1,1,2,1,2,2,3];
 const tab=new Int32Array(8*16*2*6);
 for(let em=0;em<8;em++)for(let c=0;c<16;c++)for(let arc=0;arc<2;arc++){
  let out0=c&1,in1=c&2,out1=c&4,in2=c&8;
  for(let a=1;a<8;a++)for(let b=1;b<8;b++){
   // sources a, sinks b; bits represent segment occupancies
   let end0=(b&1)||(!(em&1)&&out0)||((em&1)&&!(a&1));
   let start1=(a&2)||(!(em&2)&&in1);
   let end1=(b&2)||(!(em&2)&&out1);
   let empty1=(em&2)&&!(a&2)&&!(b&2);
   let middle=empty1?arc:(start1&&end1);
   let start2=(a&4)||(!(em&4)&&in2)||((em&4)&&!(b&4));
   if(!end0||!middle||!start2)continue;
   let f=F[ps[a]],g=F[ps[b]],off=((em*16+c)*2+arc)*6;
   for(let i=0;i<3;i++)for(let j=0;j<3;j++)tab[off+bases.indexOf((i+1)*(j+1))]+=f[i]*g[j];
  }
 }

 const poly=Array(d**4);for(let i=0;i<d;i++)for(let j=0;j<d;j++)for(let k=0;k<d;k++)for(let l=0;l<d;l++){
 let empty=(i===n?1:0)|(j===n?2:0)|(l===n?4:0);if((j===n)!==(k===n))continue;
 let T=new Map;
 for(let side=0;side<2;side++){
 let vars=Array.from(new Set((side?[tau[i],tau[j],k,l]:[i,j,tau[k],tau[l]]).filter(x=>x!==undefined&&x<n)));
 let K=1<<vars.length,F=new Int32Array(K*6),M=new Int32Array(K);
 for(let t=0;t<K;t++){let I=0;for(let v=0;v<vars.length;v++)if(t>>v&1)I|=1<<vars[v];M[t]=I;let p=x=>x===n?0:I>>x&1,q=x=>x===n?0:1-(I>>tau[x]&1);let P=side?q:p,Q=side?p:q,c=P(i)|((1-P(j))<<1)|(Q(k)<<2)|((1-Q(l))<<3),o=(empty*16+c)*12+(side?0:6);for(let h=0;h<6;h++)F[t*6+h]=tab[o+h]}
 for(let v=0;v<vars.length;v++)for(let t=0;t<K;t++)if(t>>v&1)for(let h=0;h<6;h++)F[t*6+h]-=F[(t^(1<<v))*6+h];
 for(let t=0;t<K;t++){let a=T.get(M[t]);if(!a){a=Array(6).fill(0);T.set(M[t],a)}for(let h=0;h<6;h++)a[h]+=F[t*6+h]}
 }
 let z=[];for(let [m,a] of T)if(a.some(x=>x))z.push(m,...a);poly[((i*d+j)*d+k)*d+l]=Int16Array.from(z)
 }
 return W=>{let T=tensor(W,tau),A=new Float64Array(N*6),rows=0;for(let i=0;i<T.length;i++){let w=T[i];if(!w)continue;rows++;let p=poly[i];for(let j=0;j<p.length;j+=7){let m=p[j]*6;for(let h=0;h<6;h++)A[m+h]+=w*p[j+1+h]}}
 for(let v=0;v<n;v++)for(let s=0;s<N;s++)if(s>>v&1)for(let h=0;h<6;h++)A[s*6+h]+=A[(s^(1<<v))*6+h];
 return {result:Array.from({length:N},(_,s)=>Array.from(A.slice(s*6,s*6+6))),rows}
 };
}


function extend(W,tau,b){let n=W.length,A=[...W,0,0];function edge(i,j,f){if(f)A[i]|=1<<j;else A[j]|=1<<i}for(let i=0;i<n;i++){let f=b>>i&1;edge(n,i,f);edge(n+1,tau[i],!f)}edge(n,n+1,b>>n&1);return A}
function* perms(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(let r of perms(a.filter((_,j)=>j!==i)))yield [a[i],...r]}
function relabels(n){let a=n%2,m=Math.floor(n/2),gs=[];for(let p of perms(Array.from({length:m},(_,i)=>i)))for(let f=0;f<1<<m;f++){let g=a?[0]:[];for(let j=0;j<m;j++){g[2*j+a]=2*p[j]+a+(f>>j&1);g[2*j+a+1]=2*p[j]+a+1-(f>>j&1)}gs.push(g)}return gs}
function packed(W,perm){let v=0,n=W.length,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(W[perm[i]]>>perm[j]&1)v+=2**k;k++}return v}
function extendReps(cores,tau){let n=tau.length+2,gs=relabels(n),id=gs[0],seen=new Set(),ret=[];for(let W of cores)for(let b=0;b<1<<(n-1);b++){let A=extend(W,tau,b),x=packed(A,id);if(seen.has(x))continue;ret.push(A);for(let g of gs)seen.add(packed(A,g))}return {ret,seen:seen.size,tau:[...tau,n-1,n-2]}}

// Enumerate the two parities separately, including both actual port orientations via I↔J.
function leading(W){let n=W.length,N=1<<n,M=N-1,E=new Int32Array(N*n),H=new Int32Array(N);H[0]=1;for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;for(let s=1;s<N;s++){let x=s;while(x){let b=x&-x;x^=b;let i=31-Math.clz32(b),v=E[s*n+i];H[s]+=v;if(!v)continue;let q=W[i]&~s;while(q){let c=q&-q;q^=c;E[(s|c)*n+31-Math.clz32(c)]+=v}}}let z=0;for(let s=0;s<N;s++){let rest=M^s;for(let t=rest;;t=(t-1)&rest){z+=H[s]*H[t]*H[rest^t];if(!t)break}}return 2*z}
let by=new Map;
for(let odd=0;odd<=1;odd++){let cores=odd?[[0]]:[[]],tau=odd?[0]:[];
 for(let n=odd?1:2;n<=9;n+=2){if(n>1){let r=extendReps(cores,tau);cores=r.ret;tau=r.tau;let m=n>>1;if(r.seen!==2**(m*m+odd*m))throw Error("orbit coverage")}
  for(let i=0;i<cores.length;i++){let W=cores[i],g=leading(W);if(!by.has(g))by.set(g,[]);by.get(g).push({n,W,tau})}
 }
}
let cnt=Array(10).fill(0),groups=Array(10).fill(0),min=Array(10).fill(Infinity),compilers=new Map,cross=0;
for(let [lead,cs] of by){
 let maps=new Map,all=new Map;
 for(let {n,W,tau} of cs){if(!compilers.has(n))compilers.set(n,compiler(tau));let a=compilers.get(n)(W).result;
  if(!maps.has(n))maps.set(n,new Map);let map=maps.get(n);
  for(let c of a){if(c[5]!==lead)throw Error("leading");let k=c.slice(1).join(",");if(all.has(k)&&all.get(k)!==n)cross++;all.set(k,n);if(!map.has(k))map.set(k,new Set);map.get(k).add(c[0]);cnt[n]++}
 }
 for(let [n,map] of maps){groups[n]+=map.size;for(let g of map.values()){let a=[...g].sort((x,y)=>x-y);for(let j=1;j<a.length;j++)min[n]=Math.min(min[n],a[j]-a[j-1])}}
}
if(cnt.slice(1).join()!=="2,4,16,32,256,768,11264,45056,1409024")throw Error("settings");
if(groups.slice(1).join()!=="2,4,16,32,252,666,10882,43510,1397940")throw Error("groups");
if(min.slice(1).join()!=="Infinity,Infinity,Infinity,Infinity,4,4,4,4,4"||cross!==0)throw Error("collision");
```

## Archive connections

- [Order-15 gap-two detour and endpoint Smith certificates](https://github.com/eliottcassidy2000/math/commit/102c7924afc01bcbc097c24c6f0f243450567fb5) gives a finite strong +2 but does not satisfy renewable zero load.
- [No intact-module preservation of gap two](https://github.com/eliottcassidy2000/each-problem/commit/936216c44aae215e539d4b9a633c1625c6c68ce8), [star span versus Hamilton-only quotient](https://github.com/eliottcassidy2000/math/commit/0c97276f73690ce0661c8baa30eeb310c4c7e1cd), and [residue-phase-incidence programs](https://github.com/eliottcassidy2000/math/commit/72bce8b3c58556d276127e52b2dc792ac461da83) separate the whole three-cover tensor from a single port contrast.
- [Haar numerator singular counts](https://github.com/eliottcassidy2000/math/commit/10d892139af6cdf936ae5b35fbcad7489f469dbe) is a parallel exact named multilinear register, not a theorem identifying tournament Hamilton counts with Collatz.
