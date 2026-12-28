# One-pass exact mean of complementary-pair Hamilton cut profiles and the three order-19 siblings

Let T be a tournament on odd n=2m+1 named sites. Add a,b with a→b, give a outgoing incidences to a cut S of size m and b the complementary incidences. Let F_T(S)=H(T+{a,b}). If T is regular this two-extension preserves regularity, and if T is prime it preserves primeness. We derive an exact mean of F_T over all binom(n,m) balanced cuts in one old-order subset DP, not a degree-four interpolation or enumeration of child tournaments.

This is an **absolute center screen**, not exact intersection of the two integer-valued cut images. Means, even overlapping convex hulls, do not imply an adjacent-value child.

## Classify old permutations and insertion slots

For an old permutation, mark the backward consecutive arcs (bad gaps). Any Hamilton path after adding the two newcomers determines one old permutation with at most two bad gaps, all covered by insertion slots. Let B_j count permutations with exactly j bad gaps; H=B_0. Let E_1 count B_1 permutations whose sole bad gap is the first or last internal gap. Let E_2 count B_2 permutations whose two bad gaps are consecutive.

For slots 0,...,n (front, internal, back), let w(i,j) be the expected number of valid insertions of the two newcomers at slots i≤j of an old permutation when those slots contain every bad gap. For i=j only order a,b is allowed; for i<j sum both assignments. Write x_i=1 iff a beats old site i, so b has complementary incidences. Each possible insertion prescribes at most four distinct old bits, unless it has conflicting prescriptions (then weight zero). For r distinct prescribed bits, c of them equal one, the exact probability is
\[
\frac{(m)_c(n-m)_{r-c}}{(n)_r}
\]
with falling factorials. Hence these weights depend only on slot positions, not the old permutation or its labels.

With D=(n)_4 use integer numerator weights W0= D Σ_(i≤j)w(i,j), W1= D Σ_{j} w(i,j) at an interior gap 2≤i≤n−2, W1edge for i=1 or n−1, W2near=D w(i,i+1) for two neighboring internal gap indices, W2far=D w(i,j) for nonconsecutive internal gaps. Count all valid insertions:
\[
\overline F_T = \frac{W_0H+W_1(B_1-E_1)+W_{1,e}E_1+W_{2,f}(B_2-E_2)+W_{2,n}E_2}{D}.
\]
For n=19, (D,W0,W1,W1edge,W2near,W2far)=(93024,3691584,316800,329760,24480,12960). They are generated exactly by slot enumeration, including the case where the two separated insertions share a middle old vertex (where the bit must agree, not treated as independent).

## Reconstructing the two positional boundary counts from old subset cards

Let H_(n−1)=Σ_v H(T−v). Every (n−1)-vertex Hamilton path with omitted vertex added at front gives either an old Hamilton path or an old permutation with its sole bad gap at the front. The analogous append count gives the other endpoint. Thus E_1=2(H_(n−1)−H), n≥3.

Put J=Σ_v [G_2(T−v)−2H(T−v)], where G_2 counts two ordered paths partitioning the card, empty allowed. A term of J is a permutation with singleton middle run v and two nonempty directed paths before and after it, i.e. two *consecutive* cut gaps covering all bad gaps. If H, there are n−2 possible consecutive pairs; if B_1, there are two except at an endpoint, where one; if B_2, one exactly when they are consecutive. Consequently E_2=J−(n−2)H−2B_1+E_1.

One old-order DP stores the number of permutations of each subset ending at a named vertex, with bad-gap count 0,1,2. This gives H,B_1,B_2 and H(T[A]) for every A. Count every G_2(T−v) by one complementary-subset convolution, O(n2^n) additions. All computations together are O(n²2^n) time and O(n2^n) storage. For n=19 all six DP counts and convolution totals fit exactly in JavaScript safe integers, verified at every state and subtotal; final rational numerators use BigInt.

## Closed five-register formula (no slot enumeration needed)

For n=2m+1≥5 put a=m(m+1)/(n(n−1))=(m+1)/(2n) and f=2(m)_2(m+1)_2/(n)_4=m(m+1)/(2n(n−2)). These are respectively the adjacent internal two-slot weight and the separated internal two-slot weight. The other slot weights are: same internal slot a, same terminal slot (m+1)/n, adjacent endpoint/internal pair 2a, nonadjacent endpoint/internal pair a, and both terminals m/n. Thus normalized W_0=(4n−3)a+((n−2)(n−3)/2)f+2(m+1)/n+m/n; W_1=5a+(n−4)f; W_1edge=W_1+f; W_2near=a; W_2far=f. Here normalized means divided by D.

Use B_1=G_2−(n+1)H and B_2=G_3−(n+1)B_1−binom(n+2,2)H from the ordered-color insertion transform. Substitution yields the compact exact formula
\[
\boxed{\overline F_T=(3f-1/n)H(T)+3(a-f)G_2(T)+fG_3(T)+2f\sum_v H(T-v)+(a-f)\sum_v G_2(T-v).}
\]
All coefficients are positive for n≥5. This identifies exactly five ordinary card registers sufficient for the absolute mean. Unlike the complete quartic bank it forgets where the cuts are, but unlike a residue chart it retains their actual average count. All six 19-site numerators below independently agreed with this closed formula.

## Exact sibling means

Using the corrected order-17 masks
72616622264164611570371916158927029381419 and
72680469911973274570958228928799450307157,
reconstruct each order-19 pair by the listed cut win masks (first newcomer beats old vertices with bit 1, newcomer arc a→b). This also recovers the published first pair's full-width masks exactly. All six parent counts independently agree with the three gap-two pairs.

| Rung sibling cuts | H(left), H(right) | Mean of its left 21-site profile | Mean of its right 21-site profile | exact difference numerator (denominator 93024) |
|---|---|---:|---:|---:|
| 56656,5106 | 1165238325729,1165238325727 | 123257813172802.17 | 123268191232115.06 | 965408589519552 |
| 45238,108739 | 1165048293285,1165048293287 | 123247302825144.19 | 123256390828833.81 | 845402455222848 |
| 31320,119908 | 1165540384441,1165540384439 | 123278057231923.10 | 123286846240270.64 | 817588712521152 |

The displayed means are rounded decimals; the exact numerators in the replay are authoritative. The third sibling has the closest expected child center, about 8.789 billion apart rather than the first's 10.378 billion. The scale of the separation shows that agreement of the parent count up to two does not force agreement of the extension center: the endpoint and consecutive-gap ledgers change by billions. This cheap screen ranks siblings without regenerating their 4,067-evaluation quartic banks, but closeness of means alone cannot tell whether some absolute integer count actually overlaps.

## Exact checks and sources

Direct child Hamilton DP summed all balanced cuts of regular parent orders 5,7,9,9 (10,35,126,126 cuts). The exact sums 1730,114153,11655054,11666726 agree with the rational mean formula. The parent sibling reconstruction and six order-19 DPs were replayed independently. Related [all-padding normalized center bank](https://github.com/eliottcassidy2000/math/commit/82884d6c0bd022a767c371f12e4e5cdbb97019), [Johnson layer reliability](https://github.com/eliottcassidy2000/math/commit/6dbe44d627283d0fe07add7b62db1037c3c14cac), [spectral gap-two ladder](https://github.com/eliottcassidy2000/math/commit/c77241c9dbcd16e8188f96889ed688aef4fb4857), and [strong tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3). This is a new evaluation functional on the literal cut family, not a proof of indefinite regular-prime adjacency or Chan–Pak.

### Reproducible JavaScript for the one-pass means
```javascript
const {avg,weights,moments}=new Function("\nfunction maskToIn(n,mask){let v=Array(n).fill(0),k=0,M=BigInt(mask);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if((M>>BigInt(k))&1n)v[j]|=1<<i;else v[i]|=1<<j;return v}\nfunction moments(n,mask){let inM=maskToIn(n,mask),M=1<<n,K=1<<(n-1),d0=new Float64Array(n*K),d1=new Float64Array(n*K),d2=new Float64Array(n*K),t0=new Float64Array(M),t1=new Float64Array(M),t2=new Float64Array(M),bases=Array.from({length:n},(_,v)=>v*K),low=Array.from({length:n},(_,v)=>(1<<v)-1),high=low.map(x=>~x);function idx(s,v){return bases[v]+(s&low[v])+((s&high[v])>>1)}\nfor(let s=1;s<M;s++){let a=s,s0=0,s1=0,s2=0;while(a){let vb=a&-a,v=31-Math.clz32(vb),r=s^vb,id=idx(r,v);if(!r){d0[id]=1;s0++;a^=vb;continue}let good=r&inM[v],g0=0,g1=0,g2=0;while(good){let ub=good&-good,u=31-Math.clz32(ub),p=idx(r^ub,u);g0+=d0[p];g1+=d1[p];g2+=d2[p];good^=ub}let h1=g1+t0[r]-g0,h2=g2+t1[r]-g1;d0[id]=g0;d1[id]=h1;d2[id]=h2;s0+=g0;s1+=h1;s2+=h2;a^=vb}if(!Number.isSafeInteger(s0)||!Number.isSafeInteger(s1)||!Number.isSafeInteger(s2))throw Error(\"unsafe\");t0[s]=s0;t1[s]=s1;t2[s]=s2}\nlet all=M-1,H=t0[all],B1=t1[all],B2=t2[all],card=0,J=0;for(let v=0;v<n;v++){let s=all^(1<<v);card+=t0[s];let g2=0;for(let t=s;;t=(t-1)&s){g2+=t0[t]*t0[s^t];if(!t)break}g2+=2*t0[s];if(!Number.isSafeInteger(g2))throw Error('g2');J+=g2-2*t0[s]}let edge=2*(card-H),near=J-(n-2)*H-2*B1+edge;if(near<0||near>B2||edge<0||edge>B1||!Number.isSafeInteger(J))throw Error(JSON.stringify({H,B1,B2,J,edge,near}));return {H,B1,B2,edge,near,J,card}}\nfunction weights(n){let m=(n-1)/2,D=n*(n-1)*(n-2)*(n-3),fall=(x,r)=>{let z=1;for(let i=0;i<r;i++)z*=x-i;return z};\nfunction prob(i,j,ord){let w=[];for(let t=0;t<=n;t++){if(t===i&&t===j)w.push(n,n+1);else if(t===i)w.push(ord?n+1:n);else if(t===j)w.push(ord?n:n+1);if(t<n)w.push(t)}let x=new Map;for(let a=0;a<w.length-1;a++){let u=w[a],v=w[a+1];if(u<n&&v<n)continue;if(u>=n&&v>=n){if(u!==n)return 0;continue}let k=u<n?u:v,b=u<n?(v===n?0:1):(u===n?1:0);if(x.has(k)&&x.get(k)!==b)return 0;x.set(k,b)}let r=x.size,c=[...x.values()].reduce((a,b)=>a+b,0);return fall(m,c)*fall(n-m,r-c)*D/fall(n,r)}\nlet W=Array.from({length:n+1},()=>Array(n+1).fill(0)),W0=0;for(let i=0;i<=n;i++)for(let j=i;j<=n;j++){let v=prob(i,j,0)+(i===j?0:prob(i,j,1));W[i][j]=W[j][i]=v;W0+=v}let groups=[];for(let i=1;i<n;i++)groups.push(W[i].reduce((a,b)=>a+b,0));let near=W[1][2],far=W[1][3];for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)if(W[i][j]!== (j===i+1?near:far))throw Error(\"bad two\");if(groups.slice(1,-1).some(x=>x!==groups[1])||groups[0]!==groups.at(-1))throw Error(\"bad one\");return {D,W0,W1:groups[1],W1edge:groups[0],W2near:near,W2far:far}}\nfunction avg(n,mask){let a=moments(n,mask),w=weights(n);let num=BigInt(a.H)*BigInt(w.W0)+BigInt(a.B1-a.edge)*BigInt(w.W1)+BigInt(a.edge)*BigInt(w.W1edge)+BigInt(a.B2-a.near)*BigInt(w.W2far)+BigInt(a.near)*BigInt(w.W2near);return {a,w,num:String(num),mean:Number(num)/w.D}}\nreturn {avg,weights,moments}\n")();
const siblings=[["2135033600736196382841159169759568841126177262119211","2029806461348857634933855908050342759994963179444821"],["2124071978856677037759449522814336361344484031441195","2498195256951341597960605163264788164231303371070037"],["2042228243988958665812434762367000058565906164197675","2509179001170076617762402401946911957709671926438485"]];
for(let i=0;i<siblings.length;i++)for(let m of siblings[i])console.log(i,m,avg(19,m));
```

## An exact first-sibling range bracketing certificate

The first sibling's balanced cut convex hulls also intersect. For its right parent the cut 87381 (nine selected old sites) gives H=123247789223529 by direct 21-site endpoint DP, below the exact left mean 11465934812586750816/93024=123257813172802.17... . The right mean is larger than that left mean. Hence the right convex hull contains the left mean, and so does the left convex hull by definition. This is a certificate from one actual child and two exact means, even if several previously sampled cuts had disjoint sample hulls. It proves nonempty intersection of the real convex hulls, not intersection of the discrete attainable H-values. The first sibling's exhaustive absence of an adjacent child is not contradicted.

Independent child DP (compact last-vertex subset table):

```javascript
function Hchild(n,mask,S){let N=n+2,ins=Array(N).fill(0),k0=0,M0=BigInt(mask);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k0++)if((M0>>BigInt(k0))&1n)ins[j]|=1<<i;else ins[i]|=1<<j;for(let i=0;i<n;i++)if(S>>i&1){ins[i]|=1<<n;ins[n+1]|=1<<i}else{ins[n]|=1<<i;ins[i]|=1<<(n+1)}ins[n+1]|=1<<n;let M=1<<N,K=1<<(N-1),D=new Float64Array(N*K),bases=Array.from({length:N},(_,v)=>v*K),low=Array.from({length:N},(_,v)=>(1<<v)-1),hi=low.map(x=>~x);function idx(s,v){return bases[v]+(s&low[v])+((s&hi[v])>>1)}
let all=M-1;for(let s=1;s<M;s++)for(let a=s;a;a&=a-1){let b=a&-a,v=31-Math.clz32(b),r=s^b,id=idx(r,v);if(!r){D[id]=1;continue}let good=r&ins[v],sum=0;for(;good;good&=good-1){let ub=good&-good,u=31-Math.clz32(ub);sum+=D[idx(r^ub,u)]}if(!Number.isSafeInteger(sum))throw Error('unsafe');D[id]=sum}let ans=0;for(let v=0;v<N;v++)ans+=D[idx(all^(1<<v),v)];if(!Number.isSafeInteger(ans))throw Error('unsafe result');return ans}
console.log(Hchild(19,'2029806461348857634933855908050342759994963179444821',87381));
```

## Independent hull witnesses on all three sibling pairs

The following direct 21-site DP results show all three independently, without relying on a projected residue:

* First pair: left cut 511 = 123245703867943; right cut 87381 = 123247789223529. Left mean 123257813172802.17... and larger right mean give overlap at least [123247789223529,123257813172802] on integer endpoints of the real hull.
* Second pair: left cut 511 = 123255611393261; right cut 87381 = 123253801949925. Together with left mean below both and right mean above both, the real hull intersection contains [123253801949925,123255611393261].
* Third pair: right cut 87381 = 123273633825245 lies below the exact left mean 123278057231923.10... , while the right mean is higher; hence both real hulls contain that exact rational left mean.

The cut values are actual Hamilton counts; the bracket endpoints are not all attained. This independently certifies real-range overlap for all three, not adjacency or value equality. The exact 21-site child DP above can evaluate all these masks and cuts.
