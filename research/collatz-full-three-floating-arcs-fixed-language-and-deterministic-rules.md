# Full three-floating-arc width .30, and the single-word phase-language lemma

2026-12-27. The [three-arc .22](https://github.com/eliottcassidy2000/math/commit/715d7d8b3adf879082bb2bef5df7c45f0ae52ffa) and [two-arc .30](https://github.com/eliottcassidy2000/math/commit/7946b804ddec5aa900f59b64726a6c479b33b8c2) all-height results strengthen to **three arbitrary floating arcs of total width .30, all heights**. Any cut a in [0,1], beta=log_2 3, baseline b_j=max(j,floor(beta*j-a)), k=ceil(beta*r); backward shifts by one on any subset supported by a common union E of up to three arcs, with final positions strictly increasing and j<=i_j<=floor(beta*j), force actual first strict descent at k, apart from seed1,r1. Jointly legal adjacent shifts are included. This is restricted Collatz.

The central improvement is not another endpoint-count DP: the repeat argument needs the factor language of a **single hypothetical itinerary**, not the union of languages over every possible E. This also gives a much broader deterministic and set-valued phase rule theorem below.

## Single-word phase-language lemma

Fix one word's cut and E, which may differ from word to word. In the pre-crossing region away from initial clamp and terminal marks, a physical interval of L parity bits is determined by the relevant expanded baseline positions in [t-1,t+L] plus their shifts. Let j0 be the first baseline mark in that expanded interval. The offset d=b_(j0)-(t-1) lies in {0,1}, because mechanical gaps are 1 or 2. Put u={beta*j0-a}. The next baseline positions relative to b_(j0) are floor(beta*h+u), and their phase marks are {u+beta*h}, fixed by the one rotation phase u. The at most n=ceil(.631(L+2))+1 relevant consecutive ranks may be padded with virtual ones.

Across u on its circle, floor(beta*h+u) has at most one discontinuity per h; together with membership 1_E({u+beta*h}), there are at most (2m+1)n boundary phases if E has m arcs. Allow at most one pattern on each open cell and one at each boundary itself (closed or singleton arcs need not have half-open behavior). Multiply by the two start offsets. Therefore at most 4(2m+1)n+2 joint baseline+mask patterns. No extra factor for different endpoints E is appropriate: a single itinerary has a single union. If B(n) is a uniform occupancy cap for E on n consecutive rotation phases, independent backwards choices give
 Q(L)=[4(2m+1)n+2] 2^B(n).
This is valid uniformly over words because it bounds each individual factor language, not because every word shares E. The old global union-of-languages bounds remain valid but are unnecessarily large for literal repetition. Chronological legality can only reduce the count.

More generally let A(u) be a nonempty subset of {-1,0,1}, fixed for one word, piecewise constant with at most d boundary points (arbitrary values at these points allowed). Choose the shift at rank j from A({beta*j-a}), imposing the final legality as before. Put
 M(n)=max_u product_(h=0..n-1)|A({u+beta*h})|.
Then Q(L)=[4(d+1)n+2] M(n). This accounts separately for deterministic phase variation and independent options; arbitrary signed choices, fixed-direction masks, and mixtures fit the same statement. A sufficient all-length certificate for that seed is
 2^70 [Q(L)+L+12]^(5.27) < x .
Indeed the [Padé bounds](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) then give both the physical crossing horizon and the cycle-minimum contradiction.

For a deterministic rule A(u) singleton, M(n)=1. With y=log2(x), Q+L+12<=8(d+1)(y+11). Consequently **d+1<=2^-17 x^(1/5.27)/(y+11)** suffices at any height satisfying it (70-14*5.27<0). In particular, for y>=2000, up to floor(x^(1/6)) phase boundaries are allowed, even if the cumulative density of legal shifts is large. The endpoint calculation 2000-70-5.27(2000/6+log2(2011)+4)>94 and increasing margin proves this claim. This improves exponentially on the [earlier deterministic y/50 boundary budget](https://github.com/eliottcassidy2000/math/commit/7bd538da9dac0b21c4e3ff0bf2f8b0f1ff2c73e865). The fixed rule assumption is essential.

## Three-arc .30 finite height certificate

Apply the cached threshold join from the .22 proof with m=56 original odd ranks, chronological split h=28, three-gap test, width .30, X=10^19, L0=86. The lower L0 seed bits depend only on these marks, not later edits. Quantized phase F=2^32 with exact interval floors, width allowance .30F+6, top three cyclic gaps. Cache each unchanged chronological half, use divisible right-residue quotient buckets, check both seam and actual joint cover. All accepted positive residues <=X are individual integer seeds since X<2^86. Replay:
- maximum half-bank sizes 148,990 left, 389,466 right;
- 991,375 bucket comparisons, 267,540 low-residue hits, 4,994 combined-legal hits;
- 3,227 distinct physical seeds, minimum 931489684018919;
- zero failed actual first coefficient crossings, largest crossing 224 shortcut steps.
For r<56 a failure satisfies x<78336 by q306; the [independent scan](https://github.com/eliottcassidy2000/math/commit/7946b804ddec5aa900f59b64726a6c479b33b8c2) already tested every odd seed 3..78335. Thus all failures have x>10^19, whatever r.

## Exact maximal occupancy and coarse capacity

For n<=300, sort its F-quantized phase points and unwrap the consecutive circular scan starting at each possible first selected site. State (u,s,last) retains minimal spent width with u<=3 nonempty runs, s selected sites and last selected flag. Skip costs zero and resets last; start another run at any next site (even adjacent) costs zero; extending an existing run from previous selected site costs its phase gap. This counts occupancy, not arbitrary actual edits: when an interval covers points, include every point within its endpoints, so no optimal occupied run skips an internal site. The .30F+6 allowance contains all rounding errors of three spans. Maximum s over states within width is Bsmall(n). Extra quantization only overcovers. It is monotone in n by adding a phase point.

For larger n, a rotated q-grid upper capacity is floor(.30q+3+6q|q delta-p|), delta=beta-1. Exact outward 128-bit log comparisons verify strict bounds <B_q+1 for the following:
|q|p|B_q|
|---:|---:|---:|
|190537|111457|57164|
|111202|65049|33367|
|79335|46408|23806|
|31867|18641|9565|
|15601|9126|4685|
|665|389|202|
|306|179|97|
|53|31|19|
|41|24|19|
|12|7|8|
|1|—|1|

Remainder DP f(j)=min_(q<=j)(B_q+f(j-q)), f(0)=0, for j<190537; exact maximum excess numerator 190537 f(j)-57164 j=18054617 at j61991, less than 95*190537. The monotone hull of k*57164+f(j), n=190537k+j, gives occupancy <=57164n/190537+95. Let B(n) be this hull, min with Bsmall(n) for n<=300. Set
 Q(L)=(28n+2)2^B(n), W(L)=Q(L)+L+12.
Both are nondecreasing. The displayed capacity and n<.631L+3.262 give
 log2 W(L)<.18931 L+log2(L+3)+102.

## Exact single height ladder and tail

For each band x in [10^D,10^E], Lmax=bitlength(10^E+1)+7; use W=W(Lmax), first common convergent denominator q>2W. If 2Wq<10^D then any failed terminal crossing must have r>W (otherwise x<2Wq), while every positive cycle with period<=Q has minimum<2Wq<x. This uses the same rational separation q>2W for both claims.
Use 190000-bit outward atanh logs, 55,528 common convergents, last denominator 94,988 bits. Exact ledger:

|D|E|Lmax|bits W|bit margin|
|---:|---:|---:|---:|---:|
|19|20|74|30|1|
|20|21|77|30|3|
|21|22|81|31|5|
|22|23|84|33|4|
|23|24|87|34|6|
|24|25|91|35|8|
|25|26|94|35|12|
|26|27|97|35|15|
|27|28|101|36|16|
|28|29|104|38|15|
|29|30|107|38|18|
|30|31|110|40|16|
|31|32|114|42|18|
|32|33|117|42|22|
|33|34|120|42|25|
|34|35|124|44|23|
|35|52|180|54|5|
|52|78|267|72|28|
|78|117|396|94|69|
|117|175|589|141|103|
|175|262|878|214|150|
|262|393|1313|285|298|
|393|589|1964|419|466|
|589|883|2941|604|742|
|883|1324|4406|876|1178|
|1324|1986|6605|1304|1787|
|1986|2979|9904|1940|2714|
|2979|4468|14850|2877|4141|
|4468|6702|22271|4306|6229|
|6702|10053|33403|6389|9485|
|10053|15079|50099|9536|14322|
|15079|22618|75143|14296|21498|
|22618|33927|112711|21409|32313|
|33927|50890|169060|32101|48498|
|50890|76335|253587|48061|72928|
|76335|100000|332200|62950|127677|

All 36 pass. For x>=10^100000, y=log2(x)>332000 and L<=y+8, direct bound
 70+5.27[.18931(y+8)+log2(y+11)+102]<y
has margin >63 at 332000, strictly increasing. The pinned Padé terminal and cycle-minimum bounds then give r>W and forbid every positive cycle of period <=Q whose minimum is >=x.

In either range, before the crossing x<=T^t(x)<16(x+t) from the exact affine carry. We have Q+6<x and Q+L+12<r. Among Q(L)+1 physical parity windows starting t=6,...,Q(L)+6 before physical time r, two coincide. Their state values are less than 32x<2^L, and parity coding is injective modulo 2^L, so they are the same positive ordinary integer. The resulting cycle lies before crossing, minimum>=x, contradiction. This completes the theorem.

## Replay

```js
const thresholdJoin=(m,h,kArcs,width,Xstr)=>{let X=BigInt(Xstr),S=1n<<128n,F=2**32,FB=BigInt(F),W=width*F+2*kArcs;
function log(d){let z=0n,p=BigInt(d);for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let[l2,h2]=log(3),[l3,h3]=log(2),b0=[],ph=[];for(let j=0;j<m;j++){let J=BigInt(j)*FB,a=J*l3/h2,b=J*h3/l2;if(a!==b)throw Error("phase");b0.push(Number(a/FB));ph.push(Number(a%FB))}
let L=b0[m-1]-1,M=1n<<BigInt(L),mask=M-1n,sh=BigInt(b0[h]-2),unit=1n<<sh,Umod=M>>sh,R=Number(Umod),rMask=Umod-1n;
if(L-Number(sh)>53||h>53||m-h>53||X>=M)throw Error("split");
let inv=(2n*M+1n)/3n;if((3n*inv&mask)!==1n)inv=(M+1n)/3n;if((3n*inv&mask)!==1n)throw Error("inverse");
let bw=(X>>sh).toString(2).length,bucket=2**bw,nb=R/bucket;if(nb<2)throw Error("bucket");let w=[],p=inv;for(let j=0;j<m;j++){w.push(p);p=p*inv&mask}
let order=Array.from({length:m-1},(_,i)=>i+1).sort((a,b)=>ph[a]-ph[b]);let b=b0.slice(),left=null,right=null,rr=0,ll=0,tests=0,passes=0,legal=0,unique=new Set(),min=M,fail=[],maxSteps=0,largestLeft=0,largestRight=0;
function fits(s){if(s.length<=kArcs)return true;let top=Array(kArcs).fill(0);for(let i=1;i<=s.length;i++){let g=(i===s.length?F+s[0]:s[i])-s[i-1];for(let j=0;j<kArcs;j++){if(g>top[j]){let t=top[j];top[j]=g;g=t}}}return F-top.reduce((a,b)=>a+b,0)<=W}
function descent(x){let n=x,A=1n,D=1n,k=0;while(k<100000){if(n&1n){A*=3n;n=(3n*n+1n)>>1n}else n>>=1n;D<<=1n;k++;if(D>A){maxSteps=Math.max(maxSteps,k);return n<x}}return false}
for(let ci=-1;ci<order.length;ci++){let changed=ci<0?-1:order[ci];if(changed>=0)b[changed]=Math.max(changed,b0[changed]-1);
let base=0n,del=[];for(let j=0;j<m;j++){let bit=1n<<BigInt(b[j]);base-=w[j]*bit;del.push(w[j]*(bit>>1n)&mask)}base&=mask;
function enumerate(start,end,prev0,fn){let s=[];function dfs(j0,last,z,code){fn(z,code);for(let j=j0;j<end;j++){if(b[j]-1<j||b[j]-1<=b[j-1]-(last===j-1?1:0))continue;let x=ph[j],i=0;while(i<s.length&&s[i]<x)i++;s.splice(i,0,x);if(fits(s))dfs(j+1,j,(z+del[j])&mask,code+2**(j-start));s.splice(i,1)}}dfs(start,prev0,0n,0)}
if(left===null||changed<h){left=[];enumerate(1,h,-2,(z,code)=>left.push([z,code]))}
if(right===null||changed>=h){right=new Map();rr=0;enumerate(h,m,h-1,(z,code)=>{if(z&(unit-1n))throw Error("right divis");let Q=Number(z>>sh),k=Math.floor(Q/bucket),a=right.get(k);if(a)a.push([Q,code]);else right.set(k,[[Q,code]]);rr++})}
ll+=left.length;largestLeft=Math.max(largestLeft,left.length);largestRight=Math.max(largestRight,rr);let seam=b[h]-b[h-1]===1;
for(let[z,code]of left){let v=(base+z)&mask,alo=v&(unit-1n);if(alo>X)continue;let V=Number(v>>sh),t=Number((-(v>>sh))&rMask),lim=Number((X-alo)>>sh),key=Math.floor(t/bucket);
for(let key2 of [key,(key+1)%nb]){let a=right.get(key2);if(!a)continue;for(let[z2,c2]of a){tests++;let high=z2>=R-V?z2-(R-V):z2+V;if(high>lim)continue;let y=(BigInt(high)<<sh)+alo;if(y===0n||y>X)continue;passes++;if(c2%2&&seam&&Math.floor(code/2**(h-2))%2===0)continue;let sp=[];for(let j=1;j<h;j++)if(Math.floor(code/2**(j-1))%2)sp.push(ph[j]);for(let j=h;j<m;j++)if(Math.floor(c2/2**(j-h))%2)sp.push(ph[j]);sp.sort((a,b)=>a-b);if(!fits(sp))continue;legal++;if(y<min)min=y;if(!unique.has(y)){unique.add(y);if(!descent(y))fail.push(String(y))}}}}
if(ci%10===0)notify({ci,largestLeft,largestRight,tests,passes,legal,distinct:unique.size,fail:fail.length})
}return {m,h,kArcs,width,X:String(X),L,largestLeft,largestRight,tests,passes,legal,unique:unique.size,min:String(min),maxSteps,fail}
}
const occupancy=(n,m,widthNum=3,widthDen=10)=>{let F=2**32,S=1n<<128n,FB=BigInt(F);function log(d){let z=0n,p=BigInt(d);for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let[l2,h2]=log(3),[l3,h3]=log(2),ph=[];for(let j=0;j<n;j++){let J=BigInt(j)*FB,a=J*l3/h2,b=J*h3/l2;if(a!==b)throw Error("phase");ph.push(Number(a%FB))}ph.sort((a,b)=>a-b);ph=ph.concat(ph.map(x=>x+F));let W=widthNum*F/widthDen+2*m,best=0,inf=1e15,V=(m+1)*(n+1)*2;const idx=(u,s,l)=>((u*(n+1)+s)*2+l);
for(let i=0;i<n;i++){let prev=new Float64Array(V),next=new Float64Array(V);prev.fill(inf);prev[idx(1,1,1)]=0;for(let t=1;t<n;t++){next.fill(inf);let gap=ph[i+t]-ph[i+t-1];for(let u=1;u<=m;u++)for(let s=1;s<=t;s++){let a=prev[idx(u,s,0)],b=prev[idx(u,s,1)],z=Math.min(a,b);if(z>W)continue;let p=idx(u,s,0);if(z<next[p])next[p]=z;if(u<m){let p=idx(u+1,s+1,1);if(z<next[p])next[p]=z}if(b+gap<=W){let p=idx(u,s+1,1);if(b+gap<next[p])next[p]=b+gap}}[prev,next]=[next,prev]}for(let u=1;u<=m;u++)for(let s=1;s<=n;s++)if(Math.min(prev[idx(u,s,0)],prev[idx(u,s,1)])<=W)best=Math.max(best,s)}
return best}
console.log(thresholdJoin(56,28,3,.30,"10000000000000000000"))
console.log(occupancy(48,3))
```

Replace notify by console.log when running outside the tool. The exact grid-capacity test, remainder DP, and one-height ladder use the explicit tables above. Convergent recurrence is the outward simultaneous Euclidean algorithm from the previous proof; only threshold denominators need be retained.

## Crosswalk and next target
[September ordered-carry discrepancy](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_guards_20260921_discrepancy.md) keeps literal state height; [bounded drift entropy](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-crypto177-collatz-bounded-log-drift-entropy-obstruction.md) already suggests counting one actual tape's factors rather than a universal model bank. [June three-gap kernel](https://github.com/eliottcassidy2000/math/commit/fec059f3ddb1a1bb0da150dbe996cb25400e91f5) keeps the rational-grid width receipts. The earlier [three-arc large-height result](https://github.com/eliottcassidy2000/each-problem/commit/d3d5fe912b5ba22a3ac426aea9b519140ea7924e) and concurrent independent finite join provide complementary routes. Next: four arcs or more at ordinary height, and sharpening the occupancy bound by actual jointly legal starts (a run crossing a unit baseline gap must have its predecessor shifted; at most one local seam in a chronological split).
