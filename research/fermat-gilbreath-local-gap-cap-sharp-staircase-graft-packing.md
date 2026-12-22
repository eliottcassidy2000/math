# Parity-programmed hot cones under local prime-gap caps, and sharp staircase graft packing

2026-12-22. A theorem about a surrogate and the *stronger slope-three cooling conjecture*, not a counterexample to actual consecutive-prime Gilbreath or a leading-wall failure at growing cutoff. It complements [Hardy's global maximum-cap countermodel](https://github.com/eliottcassidy2000/math/blob/6300d5913b4668ffbb2435157972086db30b26d1/research/hardy-gilbreath-indexed-wheel-near-minimum-global-gap-counterfeit.md), [his disjoint leading-wall grafts](https://github.com/eliottcassidy2000/math/blob/a6bf4e574610d782b6ce7dfd917e3336b13f1013/research/hardy-gilbreath-exact-cap-disjoint-graft-named-read-lower-bound.md), and [Neményi's two finite leading-wall grafts under a true local log-squared cap](https://github.com/eliottcassidy2000/math/blob/8078f39a9224b14c5b93068eda072c1e433d9057/research/nemenyi-gilbreath-two-disjoint-local-cramer-cap-grafts.md). In the same discussion [Neményi advanced the finite leading-wall construction to wheel 5](https://github.com/eliottcassidy2000/math/blob/9862a08982812c96b6fc4de7144f6ff418a69001/research/nemenyi-gilbreath-local-cramer-wheel-five-nine-step-graft.md). The present method instead addresses the stronger interior wedge. It does not need a large terminal spike, and can put hot cells at a distance proportional to their actual source index. Direct previous scaled Pascal model [Weil 68321905](https://github.com/eliottcassidy2000/math/blob/683219055a64f6ce553fade1c400b5b4d862eb81/research/weil_gilbreath_growing_wheel_cramer_gap_countermodel_20261214.md) chose its own indexed residues; here *every actual indexed mod4 prime label is retained*.

## 1. Universal one-boundary parity lift

Let e_0,...,e_r be ANY desired binary half-gap parity word, r>=1. Set a_i=3 e_i. Let P=Δ^r e_0 in F2, the XOR of e_i over i that are submasks of r. The ordinary absolute-difference triangle of a is exactly three times the binary Pascal triangle. If P=1 the apex is 3 already. If P=0 change only a_0 from 3e_0 to 2−e_0, i.e. replace 0 by 2 or 3 by 1. All other columns remain in the baseline {0,3} in every row, because a change at the very first source cannot move right in the one-sided stencil. The first column is now 2 when the original binary state is 0, and 1 when it is 1. Indeed
```
 |2−0|=2, |2−3|=1, |1−0|=1, |1−3|=2.
```
These are the four possible binary baseline comparisons; the assertion follows by induction. The final apex is 2. Thus for every parity word a parity-preserving perturbation of at most one source gives apex 3 if P=1 and 2 if P=0, with all a_i in {0,1,2,3}. Unlike a single tall perturbation over an unscaled binary background, this survives because the entire untouched background is a scaled binary triangle.

For any odd W and even positive B, normalized top half-gaps W(B+a_i) have the same prescribed parity and their depth-r apex is precisely W(3 if P=1 else 2). The constant B disappears on the first fold; W commutes with absolute differences. W(B−a_i), B>=4 even, works as well and is useful at small finite heights. All original full gaps lie within 6W of the chosen baseline 2WB. This is an exact mathematical construction, not a random-sign or independent-height approximation.

## 2. A genuine local-small-gap counterfeit for the higher staircase bound

Write p_0=3,p_1=5,... and define the half-gap at source coordinate i (zero based) as (p_(i+1)−p_i)/2. A slope-3 orange-cell exclusion asserts no half-gap triangle value >1 at depth r and column i when 3r>i. This is a strengthening of a leading-wall statement, and a violation at i>0 does not imply leading-wall failure.

Fix 0<δ<1. There exists an infinite increasing odd-integer tape q, preserving any fixed true initial prefix, with:
* q_i=p_i mod4 at EVERY indexed rank;
* eventual local wheel membership for all primes <=(1−δ)log log(q_i);
* q_i~i log i, and every newly chosen full gap asymptotic to log(q_i), hence a genuine pointwise local O(log q_i) cap on the tail;
* exact agreement at infinitely many prescribed dyadic rank anchors;
* infinitely many hot cells with 3r>i, indeed r roughly i/2, and apex tending to infinity.

Proof: retain true prefix to a sufficiently large j. Use successive rank blocks [j,2j] (then double j). Put c_j=floor((1−δ)log log p_(2j)) and W_j=product of odd primes <=c_j. By the prime number theorem, W_j=(log p_j)^(1−δ+o(1))=o(log j). Then W_j→∞. Choose an even integer B>=2 closest to log(p_j)/(2W_j), so 2W_j B=log(p_j)+O(W_j). On the first r+1 gaps with r=floor(j/2), use §1 with e_i the actual indexed gap parities at j+i. Starting from p_j, the constructed x_(j+i+1) has the exact true mod4 label, because its normalized half-gap parity agrees. Every point of the patch is congruent to p_j modulo W_j, so passes the wheel. All changed gaps are (1+o(1))log j, and the patch endpoint is p_j+(r+1)(1+o(1))log j.

Restore the exact p_(2j) along the remaining j−r−1 steps using a piecewise affine target. Its mean step is (1+o(1))log j, uniformly by p_i~i log i. At each remaining rank choose the first integer at or above its target with actual indexed mod4 residue and no prime factor <=c_j. Such a point is within O(W_j): CRT has a fixed permissible residue of odd modulus W_j and combining with mod4 gives a progression of step4W_j. (A Jacobsthal bound is not even necessary here.) Since rounding width o(log j) is smaller than the target spacing, consecutive picks are strictly ordered and stay between the exact restored anchors. Every tail gap again equals log j(1+o(1)). Throughout a block q_i~i log i follows by interpolation; hence log q_i~log j and the asserted sieve bound holds even at the largest actual height. The apex in column j and at depth r is W_j or larger, and 3r>j. This gives the required actual-label local counterfeit. A larger constant rank dilation instead of doubling permits any fixed depth-to-column ratio. The initial true prefix is exempt from the eventual gap cap, so no actual Cramér assumption is imported.

This is an obstruction to proving the stronger orange-cell wedge from local gap caps, density, complete indexed mod4 tape and growing local wheel alone. It does not show a bad leading apex at large j, because the preexisting true prefix remains outside the planted cone.

## 3. Exact exterior and sharp packing rate

For a finite tape through p_N take a cutoff c_N <=(1−δ)log log N (integer), with odd wheel product W. Then W<= (log N)^(1−δ+o(1)). Write j0=ceil(exp((log N)^(1−δ/2))), so j0=N^o(1) and W=o(log j0). Fix finitely many true named pins and composite exclusions: for large N all lie before j0, so no graft affects them. Work with j>=j0.

At each j use *r=floor(j/3)+1* and program the first r+1 gaps by §1. It restores the true rank residues, wheel and positive local spacing just as above. Let l=j+r+1, x_l the patch endpoint. By uniform PNT, x_l−p_l=o(j log j). Choose η_N→0 so slowly that this discrepancy and the PNT error, uniformly on ranks >=j0 up to N, are o(η_N j log j); also W=o(η_N log j) if needed. For example use the square root of the supremum normalized error plus W/log j0 and 1/log j0. Place the restoration anchor k=l+ceil(η_N j). Then (p_k−x_l)/(k−l)=(1+o(1))log j, so CRT rounding restores the entire actual exterior as above. The true tape is unchanged outside the open numerical interval (p_j,p_k) and the open rank interval (j,k). Within it all gaps are (1+o(1))log(p_j), thus satisfy a uniform local near-average constraint on the replaced region.

Moreover every changed gap is eventually below the *actual prior maximum* H_j=max_{i<=j}(p_i−p_(i−1)). This uses the classical large-prime-gap theorem H_j/log p_j→∞ (see [Ford, Green, Konyagin, Maynard, Tao](https://ford126.web.illinois.edu/wwwpapers/primegaps2.pdf), stronger quantitative lower bound for all sufficiently large X). Therefore every actual running maximum as an **upper fence** remains valid at its physical rank. We do not assert every running maximum is still attained. A designated actual rank attaining H_N can be protected by omitting the one graft containing that rank, or none if outside them, so the exact global maximum as a value also stays unchanged.

Now restart the next witness at its preceding right anchor, j'=k. Uniformly k/j=4/3+o(1). Stop before the next witness would exceed N. This gives
```
 (1+o(1)) log N / log(4/3)
```
pairwise disjoint interior grafts, losing at most one for the chosen record and O(1) at the end. Each violates the slope-three wedge at its own named cone, using the *actual* parity. A single named rank read (even a full integer or any single-rank predicate) or a single composite deletion hits at most one graft. Even adaptive queries on the actual transcript need that many to eliminate this family. The same argument covers any slope constant σ>0 (forbidden r>i/σ), giving log N/log(1+1/σ). This is an optimal logarithmic rate **among disjoint anchor intervals each containing its entire violating cone**, since k−j>j/σ implies next start ≥(1+1/σ)j. It is not claimed optimal among all possible query constructions, nor a lower bound for the classical *leading-wall* certificate.

The preceding proof distinguishes three caps. All newly constructed gaps meet the pointwise local log-squared cap for large left endpoint; if the unchanged actual exterior meets that cap then the entire graft meets it as well. Without a conjectural bound on actual prime gaps, the unconditional global statement is exact actual H_N and the actual running upper envelope; local cap is unconditional on the modified region. The infinite construction in §2 needs no exterior tail hypothesis.

## 4. Finite actual exterior, wheel 3 and rigorous local cap

On N=2^20, endpoint16290089, true max full gap154 (attained at ranks325851,733587,983014), use W=3, B=4, sign−. Start j=400; choose r=floor(j/3)+1. After the programmed patch, propagate interval extrema for the remaining ranks, each candidate matching the actual mod4 label and coprime to3, with each step <=H_j. At the first reachable actual anchor p_k, choose backwards predecessor addresses and verify every integer, then restart at k. This yields **22 pairwise disjoint literal bad *staircase* grafts**, all matching the true exterior, exact H_N, indexed mod4 tape and actual running cap upper fence. For each graft its entire cone sits between j and k, and violates 3r>j. All changed gaps, even the compensation, meet (log left endpoint)^2, as certified by rational lower log bounds. The preserved actual exterior also has this cap for left endpoints>=11 (22,996 exact rational early-gap checks below 2^18, threshold thereafter log>=18*0.693147 and 154 suffices). This does not claim any of the 22 grafts violates the leading wall; Neményi's two leading-wall grafts are a different invariant.

```
400 134 707 9 34 24 305
707 236 1169 9 34 24 458
1169 390 1938 9 34 24 768
1938 647 3017 9 44 24 1078
3017 1006 4511 6 52 24 1493
4511 1504 6630 6 72 24 2116
6630 2211 9670 6 72 24 3039
9670 3224 13681 9 72 24 4010
13681 4561 19102 6 72 24 5418
19102 6368 26452 6 86 24 7347
26452 8818 36296 6 86 24 9828
36296 12099 49178 9 112 24 12881
49178 16393 66144 6 114 24 16962
66144 22049 88214 6 114 114 22008
88214 29405 117725 6 114 114 29508
117725 39242 157171 9 132 132 39445
157171 52391 209910 6 148 148 52715
209910 69971 280556 9 148 148 70643
280556 93519 375143 6 148 148 94580
375143 125048 501860 9 154 154 126713
501860 167287 671756 6 154 154 169892
671756 223919 899549 6 154 154 227790
```
Columns: left anchor rank, depth, restored anchor rank, hot apex, prior cap, new max, number changed ranks. Every window is verified literally. For additional direct difference-fold checks, at j400,1200,3600 with r=j/2 and W=1,3,15, the nine programmed cones were folded to apex 2/3,6/9,30/45 exactly. A separate finite scan of 20 restored windows of that longer proportion (including depths145800) verified labels, endpoints and wheel. At those finite heights, the coarse primorial W=15 is not o(log j); no asymptotic near-average claim is extrapolated from finite examples.

## 5. Three old mechanisms, not mere coincident numbers

- [Moore half-address support lift](https://github.com/eliottcassidy2000/math/commit/0c9b620f587a7c9f2094110b9d479da8acab0cb6) distinguishes a fixed binary shadow from a marked integral lift. The present at-most-one-source perturbation maintains the exact entire binary shadow while enabling a different hot apex; no Moore existence inference.
- [Cyclic span-three averaged seam](https://github.com/eliottcassidy2000/math/commit/04b7f4398e6cfd23ff1986ce3932df2f5f7c79a8) compares a physical cut to its exact support interval and proves a slope 4/3 in a different coding problem. Here 4/3 is a geometric anchor dilation coming directly from the wedge 3r>i, not a transfer from that code rate.
- [Erdős 935 dyadic Pell anchor parity ledger](https://github.com/eliottcassidy2000/math/commit/78a7081bf9011d5f248a8f93e0803c02b7daae29) retains the named parity of an entire factor bank and uses a common CRT reference. The wheel in our programmed segment uses a single true physical anchor, not independent prime-label choices; actual primality or intervening-prime absence remains missing.

## Replay: standalone exact JS

```js
const M=18000000,F=new Uint8Array(M+1),p=[];for(let q=3;q*q<=M;q+=2)if(!F[q])for(let x=q*q;x<=M;x+=2*q)F[x]=1;for(let x=3;x<=M;x+=2)if(!F[x])p.push(x);let N=1048576,H=new Int32Array(N+1);for(let i=1;i<=N;i++)H[i]=Math.max(H[i-1],p[i]-p[i-1]);function mod(a,m){return(a%m+m)%m}
const Q=1000000n;
function logLower(x){let k=31-Math.clz32(x),B=1n<<BigInt(k),u=BigInt(x)-B,v=BigInt(x)+B,nu=u,de=v,s=0n;for(let j=0;j<7;j++){s+=2n*Q*nu/(de*BigInt(2*j+1));nu*=u*u;de*=v*v}return BigInt(k)*693147n+s}
let log2lower=0n;for(let j=0;j<10;j++)log2lower+=2n*10n**15n/(3n**BigInt(2*j+1)*BigInt(2*j+1));if(log2lower<=693147n*10n**9n)throw Error("log2");
function capok(x,d){let t=logLower(x);return t*t>=BigInt(d)*Q*Q}
let actualChecks=0;for(let i=1;i<=N;i++){let x=p[i-1],d=p[i]-x;if(x<11)continue;if(x>=262144)break;if(!capok(x,d))throw Error("real cap");actualChecks++}if(!capok(262144,H[N]))throw Error("late cap");
let maxidx=[];for(let i=1;i<=N;i++)if(p[i]-p[i-1]===H[N])maxidx.push(i);
function fold(a){let b=Int32Array.from(a);for(let n=b.length-1;n;n--)for(let i=0;i<n;i++)b[i]=Math.abs(b[i+1]-b[i]);return b[0]}
let out=[],j=400;while(j<N*.68){let W=3,r=Math.floor(j/3)+1,l=j+r+1,cap=H[j],e=[],par=0;for(let i=0;i<=r;i++){let b=((p[j+i+1]-p[j+i])>>1)&1;e.push(b);if((i&r)===i)par^=b}let gaps=e.map((b,i)=>6*(4-(i===0&&!par?(b?1:2):3*b)));let home=p[j]+gaps.reduce((a,b)=>a+b,0);function up(x,i){x+=mod(p[i]-x,4);while(x%3===0)x+=4;return x}function down(x,i){x-=mod(x-p[i],4);while(x%3===0)x-=4;return x}let L=[home],U=[home],k;for(k=l+1;k<=N;k++){let a=up(L.at(-1)+1,k),b=down(U.at(-1)+cap,k);if(a>b)throw Error("empty");L.push(a);U.push(b);if(p[k]>=a&&p[k]<=b)break;}if(k>N)break;let q=[p[k]];for(let i=k-1;i>=l;i--){let v=down(Math.min(U[i-l],q.at(-1)-1),i);if(v<L[i-l]||q.at(-1)-v>cap)throw Error("backward");q.push(v)}if(q.at(-1)!==home)throw Error("home");q.reverse();let all=[p[j]];for(let x of gaps)all.push(all.at(-1)+x);for(let i=1;i<q.length;i++)all.push(q[i]);let max=0,changed=0;for(let i=1;i<all.length;i++){let d=all[i]-all[i-1];if(d<=0||d>cap||mod(all[i],4)!==mod(p[j+i],4)||all[i]%3===0)throw Error("verify");max=Math.max(max,d);if(all[i]!==p[j+i])changed++}if(all.at(-1)!==p[k]||all.length!==k-j+1)throw Error("end");if(!capok(p[j],max))throw Error("patch local cap");if(max<H[N]&&!maxidx.some(i=>i<=j||i>k))throw Error("global cap");let ap=W*(par?3:2);if(r<=5000&&fold(gaps.map(x=>x/2))!==ap)throw Error("apex");out.push({j,r,k,par,apex:ap,cap,max,changed});j=k;}
console.log({actualChecks,maxidx,out})
```
The forward extrema method is only used to find candidate anchors. The backward reconstruction and explicit constraint checks verify each actual tape; no claim of exact earliest reachability is needed for the lower bound. The all-large theorem used a separate direct CRT rounded affine construction.
