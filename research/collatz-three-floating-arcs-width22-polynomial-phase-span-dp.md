# All-height three floating phase arcs at total width .22, with polynomial fixed-component factor DP

2026-12-27. In the [full two-arc .30 theorem](https://github.com/eliottcassidy2000/math/commit/7946b804ddec5aa900f59b64726a6c479b33b8c2), allow a common union of **three** circular phase intervals of combined width <=.22. Keep any cut a in [0,1], beta=log_2 3, b_j=max(j,floor(beta*j-a)), k=ceil(beta*r), independently shift selected marks backward by one, and require jointly legal increasing positions j<=i_j<=floor(beta*j). Then every positive realization first strictly descends at k except seed1,r1. This is narrower in total width but allows a genuine third independent component at all heights. For .30 and three arcs, the [large-height result](https://github.com/eliottcassidy2000/each-problem/commit/d3d5fe912b5ba22a3ac426aea9b519140ea7924e) still gives the wide high-height bank; not claiming .30 three arcs at all heights or unrestricted Collatz.

## Exact finite source bank

Minimum total union width for up to m intervals is circumference minus the m largest gaps between successive actual chosen phases (pad zero). This criterion is monotone under adding marks. As in the [two-arc threshold join](https://github.com/eliottcassidy2000/math/commit/7946b804ddec5aa900f59b64726a6c479b33b8c2), compute floor(F{beta*j}) with exact outward 128-bit atanh bounds and F=2^32, overcover by .22F+6 to allow all possible rounding in three spans. Chronologically split at h=37 in m=70; L0=floor(beta*(m-1))-1=108. Later marks cannot alter these low bits. Within each half enforce adjacent-shift legality and the necessary three-gap test. Cache the unchanged half-bank at each new cut, testing the single remaining seam when composing. The right contributions are all divisible by unit=2^(floor(beta*h)-2). Their high quotient is an exact machine integer (at most 53 bits). A low residue target X=10^25 requires only the two cyclic high-quotient buckets of width at least floor(X/unit)+1. After modular addition, test exact residue, combined three-gap criterion and seam. Each surviving positive residue is a single actual seed because X<2^L0.

Executed: largest left/right banks 827,712 / 507,632, 1,781,022 bucket comparisons, 460,851 exact low-residue hits, 3,383 combined-legal hits, **2,251 distinct actual seeds**. Minimum 3510872221788047041371. All these actual seeds descend at their first coefficient crossing; largest crossing 289 shortcut steps, no timeouts. For r<70, failure implies x<2*128*306=78336 by convergent 485/306; [independent exact scan](https://github.com/eliottcassidy2000/math/commit/7946b804ddec5aa900f59b64726a6c479b33b8c2) already verified every odd seed 3..78335. Thus any failure must have x>10^25, regardless of r.

## New arc-factor DP: retain only the sum of signed phase-index spans

This counting algorithm applies to any fixed m and width theta<1/2, with O(m^2 n^3) arithmetic operations, rather than directly scanning n^(2m-1) endpoint names. Let n consecutive original odd-rank phases be the rotation points {beta*j}, j=0..n-1. Sort by phase, then unwrap n sites beginning at a chosen first arc's first selected point i; write a_t for the original rank of the t-th point in this unwrapped order. A nonempty arc containing selected first s and last t (s<=t) contributes width {beta*(a_t-a_s)} and has 2^max(0,t-s-1) possible supports with both endpoints forced. Distinct points ensure that this equals its actual forward span, even across wraparound; singleton span is zero.

For a partition of a support into u ordered nonempty covered runs the total width is sum of individual spans. If each partial sum<=theta, it lies in [0,theta] and equals {beta*K}, where K=sum of the signed phase-index spans a_t-a_s. K ranges between -u(n-1) and u(n-1). The discarded integer is uniquely determined because the total is <1. On adding another permitted span each summand is <=theta, so their sum <1; no wrapped phase can falsely pass the test when we require {beta*(K+J)}<=theta. Precompute validity for all K in [-m(n-1),m(n-1)] using exact outward atanh interval comparisons, including K=0. This is the crucial finite-state compression: O(mn) different width states, with no numeric phase discretization in the count itself.

Let D_u(t,K) count partitions into exactly u runs ending at site t and total index sum K, first run starting at the fixed anchor. For u=1 list all permitted end t and endpoint weights. Put P_s(K)=sum_{j<s} D_(u-1)(j,K). For subsequent runs the contribution from start s<=t is
 P_s(K-(a_t-a_s)) * 2^max(0,t-s-1),
provided its width and total width pass. DP over all starts/ends works but needs O(m^2 n^4) arithmetic operations over anchors.

To remove a scan, introduce transformed coordinate H=K-a_t and rolling vector
 C_t(H)=sum_{s<t, span(s,t)<=theta} 2^(t-s-1) P_s(H+a_s).
As t advances, double the previous vector, add P_(t-1) shifted by -a_(t-1), then remove each newly expired start s with weight 2^(t-s-1), shifted by -a_s. Expired starts form a monotone prefix of the unwrapped phase order. Recover D_u(t,K) from C_t(K-a_t) at valid K, plus singleton contribution P_t(K). Each start is inserted/removed once at each anchor and u. Each vector has O(mn) coordinates. Hence O(m^2 n^3) arithmetic operations, memory O(m n^2) (arbitrary-precision counts, not a unit-cost bit bound). Sum T_u over all endpoints and anchors. Every genuine u-arc support has at least u choices of cyclic starting arc, so
 A_m(n)=1+sum_(u=1..m) floor(T_u/u)
is an upper bound (not an assertion of unique supports). Actual valid partitions of fewer arcs are included. This quantity is nondecreasing in n because every old anchored partition survives insertion of new phase points. In particular the separate two-arc endpoint count is recovered at tested n. Independent direct vs rolling DP gave equality at n50 and75 for m3,width .22; the archived earlier two-arc figures verify the u1/u2 components.

## Factor bound and one height ladder

For L=ceil(log2(64(x+1))) and n=ceil(.631(L+2))+1, a physical window expanded by one site at both ends has <=L+3 mechanical baseline patterns and <=n named ranks. The cyclic phase order is invariant under translation. Use A_3(n) for n<=150 or coarse capacity B(n) for large n. Approximate q consecutive rotation points by the q-grid: any union of three arcs has occupancy <=.22q+3+6q|q delta-p|, delta=beta-1. Verified exact outward rational comparisons give capacities (q,p,B)=(665,389,149),(306,179,73),(53,31,15),(41,24,16),(12,7,7), plus singleton. For remainder 0<=j<665 find f(j)=min_(q<=j)(f(j-q)+B_q), f(0)=0. The maximum numerator of excess 665f(j)-149j is 24006 <37*665. Monotone hull of k*149+f(j), n=665k+j, gives B(n)<=149n/665+37.

Naming u anchors/endpoints costs at most n^(2u-1) before independently choosing interior subsets. Hence a coarse bound 4n^5 2^B(n). Define Q(L)=(L+3) times min of this and A_3(n) for n<=150, coarse otherwise, and W(L)=Q(L)+L+12. All these bounds are nondecreasing. In particular log2 W<.1414 L+6log2(L+3)+41. This pays the extra endpoint naming separately from occupancy.

Use the one-height-ladder observation: for a height band x in [10^D,10^E], Lmax=bitlength(10^E+1)+7, take W=W(Lmax), first convergent denominator q>2W. If 2Wq<10^D, every failed first crossing must have r>W (otherwise the terminal separation gives x<2Wq), and every actual cycle of period<=Q has minimum<2Wq<x. 4096-bit simultaneous outward CF expansion as in the prior proof gives 1187 common convergents, last denominator 2040 bits. Exact ledger (bit margin is bitlength(right) minus bitlength(left)):

|D|E|Lmax|bits W|margin|
|---:|---:|---:|---:|---:|
|25|26|94|40|1|
|26|27|97|41|3|
|27|28|101|41|5|
|28|29|104|42|7|
|29|30|107|43|10|
|30|31|110|44|10|
|31|32|114|45|12|
|32|33|117|45|12|
|33|34|120|46|15|
|34|35|124|47|17|
|35|36|127|47|20|
|36|37|130|48|22|
|37|38|134|49|21|
|38|39|137|49|25|
|39|40|140|50|27|
|40|48|167|55|20|
|48|57|197|61|36|
|57|68|233|67|49|
|68|81|277|107|10|
|81|97|330|121|25|
|97|116|393|135|50|
|116|174|586|154|75|
|174|261|875|214|147|
|261|391|1306|267|331|
|391|586|1954|374|547|
|586|879|2927|511|922|
|879|1000|3329|558|1793|

All 27 comparisons pass. For x>=10^1000, y=log2 x>3320, L<=y+8 and the coarse bound yields y>70+5.27 log2 W; the margin at 3320 exceeds183 and grows by derivative comparison. The [effective Padé 4.27 bound](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) gives terminal failure x<2^70 r^5.27, actual cycle minimum <2^65 q^5.27, so r>W and no period<=Q positive cycle with minimum>=x. By the ordered carry identity x<=T^t(x)<16(x+t) for t<k, Q+6<x. The Q+1 parity windows starting t=6,...,Q+6 fit before physical time r and before the crossing; two agree, their states are both below 32x<2^L, and hence equal as literal positive integers. The consequent cycle at height>=x contradicts the cycle bound. This proves the theorem.

## Replay source

```js
const finiteJoin=(m,h,kArcs,width,Xstr)=>{let X=BigInt(Xstr),S=1n<<128n,F=2**32,FB=BigInt(F),W=width*F+2*kArcs;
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
const factorDP=(n,m,widthNum=3,widthDen=10)=>{
const S=1n<<128n;function log(d){let z=0n,p=BigInt(d);for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let [l2,h2]=log(3),[l3,h3]=log(2),N=m*(n-1),off=N,V=2*N+1,valid=new Uint8Array(V),phase=[];
for(let k=-N;k<=N;k++){let J=BigInt(k),lo=J>=0n?J*l3:J*h3,hi=J>=0n?J*h3:J*l3;let a=J>=0n?lo/h2:lo/l2,b=J>=0n?hi/l2:hi/h2;
if(J<0n){if(lo%l2!==0n)a--;if(hi%h2!==0n)b--}
if(a!==b)throw Error("floor");let L=lo-a*(a>=0n?h2:l2),H=hi-a*(a>=0n?l2:h2);if(BigInt(widthDen)*H<=BigInt(widthNum)*l2)valid[k+off]=1;else if(BigInt(widthDen)*L<=BigInt(widthNum)*h2)throw Error("width ambiguous");
if(k>=0&&k<n){let F=1n<<32n,j=J*l3*F/h2,h=J*h3*F/l2;if(j!==h)throw Error("phase");phase.push([Number(j%F),k])}}
phase.sort((a,b)=>a[0]-b[0]);let order=phase.map(x=>x[1]);order=order.concat(order);let totals=Array(m+1).fill(0n),weights=Array.from({length:n},(_,d)=>1n<<BigInt(Math.max(0,d-1)));
for(let i=0;i<n;i++){
let prev=Array.from({length:n},()=>new Map());for(let t=0;t<n;t++){let J=order[i+t]-order[i];if(valid[J+off]){let w=weights[t];prev[t].set(J,w);totals[1]+=w}}
for(let u=2;u<=m;u++){let cur=Array.from({length:n},()=>new Map()),acc=new Map(),P=[],C=new Map(),l=0;
function addShift(map,K,val){let v=(map.get(K)||0n)+val;if(v===0n)map.delete(K);else map.set(K,v)}
for(let t=0;t<n;t++){if(t>0){for(let [K,v] of prev[t-1])addShift(acc,K,v);
for(let [H,v] of C)C.set(H,2n*v);
for(let[K,v]of P[t-1])addShift(C,K-order[i+t-1],v);
while(l<t&&!valid[order[i+t]-order[i+l]+off]){let weight=1n<<BigInt(t-l-1);for(let[K,v]of P[l])addShift(C,K-order[i+l],-weight*v);l++}}
P.push(new Map(acc));let dest=cur[t];for(let[K,v]of acc){dest.set(K,v);totals[u]+=v}
for(let[H,v]of C){let K=H+order[i+t];if(!valid[K+off])continue;if(v<0n)throw Error("negative");addShift(dest,K,v);totals[u]+=v}}
prev=cur}
}
let A=1n;for(let u=1;u<=m;u++)A+=totals[u]/BigInt(u);return {n,m,A:A.toString(),bits:A.toString(2).length,totals:totals.map(String)}
}
console.log(finiteJoin(70,37,3,.22,"10000000000000000000000000"))
console.log(factorDP(75,3,22,100))
```

In the finite join notify can be replaced with console.log. The .22 quantization slack is outward (the exact arithmetic factor DP does not need it). The one-ladder loop uses the listed bands and first CF denominators meeting the exact threshold; the q-grid capacities are integer comparisons against the upper interval bound. For external context, the [June three-gap kernel recursion](https://github.com/eliottcassidy2000/math/commit/fec059f3ddb1a1bb0da150dbe996cb25400e91f5) keeps rotation widths attached to continued-fraction addresses, and the [March fractional-base fibers](https://github.com/eliottcassidy2000/math/commit/667096e303b485bff4861a4d8849595133dbc354) distinguish irrational-address geometry from integer labels: the present DP uses the sum of signed labels as an exact phase-cost register. [September ordered carry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_guards_20260921_discrepancy.md) is the separate physical gate. Next target: .30 width for three components, which needs a larger finite seed threshold or a factor bound using chronological shift legality.
