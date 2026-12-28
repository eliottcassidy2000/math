# Weighted orbit entropy resolves the birthday constant for all involutions; cross-pair extreme window

Follow-up to [leading planted-to-class relabel geometry](https://github.com/eliottcassidy2000/math/commit/d832273098823dfe91b263aff5841e2716056655), [anti-pair Poisson window](https://github.com/eliottcassidy2000/math/commit/a263bad1705c063b3b6ad2f14998686874a64026), and [ordinary transposition orbit Poisson law](https://github.com/eliottcassidy2000/math/commit/c5507a6875df66c52ff22a9865f28b25c62ffed3). The March [native blue/black model S183](https://github.com/eliottcassidy2000/math/commit/6b4e23170f7a6de6fe439a9da410205e91b7aeaf) motivates local quotient injectivity, not confusion with single-arc flip models.

## 1. A weighted proof for every involution, even noncommuting, all support sizes

Plant an anti-involution σ on n=2m+f vertices, f=0,1, and choose independent fair bits on unordered σ-edge orbits. For relabel π let D_i be the degree of its orientation disagreement graph. Suppose π is an involution, moving k sites. Its transposition cycles split exactly into:
- s anti-pair swaps;
- d pairs of distinct mirrored transpositions (π transposes i,j and also σi,σj);
- t other single transpositions.
Thus k=2s+4d+2t. On each moved site assign weight w_i=1/2 for the first two types, 1 for the third; fixed sites weight0. Put g=s/2+d and W=g+t. Since the disagreement graph is π-invariant, the weighted moved-row half-sum S=(1/2)Σ_i w_i D_i equals a sum over transpositions of their representative row with the indicated weights. Any event max D_i<=n/2-u forces S<=W(n/2-u).

Every moved row has expectation >=(n-2)/2: each comparison involving a different independent bit is fair, a direct swapped pair disagrees, and an anti-orbit comparison is forced to disagree except for at most one crossed anti-partner. Therefore E S>=W(n-2)/2. Here k/4<=W<=k/2. The weight1/2 is important: one anti swap carries double row variance but costs only one site-choice exponent; two mirrored transpositions share the external comparison bits and must be charged as a single event.

**Exact variance upper envelope.** Each nonfixed π orbit of physical unordered edges e={i,j}, e'=πe gives a common Bernoulli disagreement with effective weight w_i+w_j; fixed comparisons are deterministic. Before contracting σ-bit orbits, sum of single-comparison variances <=(1/8)Σ_{i<j}(w_i+w_j)^2. After contracting, the comparison multigraph has degree <=2: every σ orbit has <=2 physical edges, each in one π pair. Thus only parallel 2-cycles inflate the variance (longer cycles have pairwise independent products). Extra parallel covariance is at most the sum of the two individual variances.

A parallel pair connecting distinct σ-bit orbits exists only when πσ(e)=σπ(e) as unordered edges. Then e is fixed setwise by σπσπ. Either both endpoints are locally commuting (πσi=σπi), or they are transposed by that commutator. The exceptional edges are disjoint, and only O(k) can have positive weight. The moved locally commuting sites are *exactly* the s anti-pair swaps and d mirrored exchanges, weight1/2. Let G be the locally commuting vertices. Thus Σ_i w_i=2W, Σ_i w_i²=g+2t=W+t; Σ_G w_i=2g, Σ_G w_i²=g; |G|<=n−2t. It follows that

Var(S) <= 1/8[(n−2)(W+t)+4W²+(n−2t−2)g+4g²]+O(k)
       <= nW/4 + (W²+g²)/2 − tg/4 + O(k).

This gives Var(S)<=nW/4+O(k²) for k=o(n), and **Var(S)<=nW/2+O(k) always**, since t+2g<=n/2 and (W²+g²)<=W(t+2g). This is the weighted alternative to the separate local-commutation entropy inequalities; it covers all involutions with one proof.

**Moderate tilt.** Center S and collapse parallel signed comparisons. Its random part is a sum J_uv X_u X_v over a bounded-degree simple graph of independent fair signs, coefficients uniformly bounded, O(kn) vertices/edges. High-temperature expansion of its MGF factors as product cosh(θJ) times a signed sum over even subgraphs of products tanh(θJ). Each nonempty even subgraph decomposes into simple cycles of length>=3. Bound the absolute sum by the product over cycles of (1+product of absolute tanh), then its log by O(kn|θ|³) as θ→0 (at most O(kn Δ^l) cycles of length l). Hence log MGF <=θ² Var(S)/2+O(kn|θ|³). The same estimate follows from exact path/cycle expansion since the involution comparison graph is degree2.

At u=(1+ε)sqrt(n log n) choose θ=4u/n for k<=n/log n: the first variance bound gives
Pr(max D_i<=n/2-u) <= exp(-(2-o(1))W u²/n).
For k>=n/log n choose θ=2u/n using the second bound:
Pr(...) <= exp(-(1-o(1))W u²/n).
The fixed mean loss W and cubic MGF correction are o(W log n) uniformly.

**Count matched to weight.** Involutions of each type triple have count at most n^(s+2d+2t)·2^d/(s! d! t!) (choosing anti pairs, mirrored pairs of anti-pairs with lift signs, ordinary site transpositions; overlaps can be discarded). For small support use crude log count <=2W log n+O(W), so summing the tilted tail over s,d,t is a geometric series tending to zero. For large support s+d+t>=W>=n/(4log n); factorial lower bounds give log count <=(d+t)log n+O(W log log n)<=W log n+o(W log n). The second tilted tail beats it, again uniformly. Therefore with high probability every involution has max D_i>=n/2−(1+o(1))sqrt(n log n). Single transpositions attain this, as independently proved in the cited work. The complete all-involution leading constant follows without assuming commuting or small support. The unrestricted longer-cycle optimum and its log-log correction remain open.

## 2. Independent cross-pair extreme replay and exact collision scale

In agreement with the independently published [cross-pair Poisson proof](https://github.com/eliottcassidy2000/math/commit/c5507a6875df66c52ff22a9865f28b25c62ffed3), count ordinary transpositions modulo σ-conjugation, not labeled twice. For each pair of anti-orbits there are two distinct comparison types. Thus N=m(m−1) orbit candidates; an external anti-pair provides two independent fair comparisons for each candidate, and distinct candidate types share only distinct unordered pairs of independent bits. A finite set of r candidates has all 2r comparisons pairwise independent at every external pair. Disjoint r-tuples give joint rare-tail probabilities (1+o(1)) times the product after conditioning on O(r²) internal bits, because fixed shifts change the moderate binomial tail by relative o(1). Overlapping configurations have at most 2r−1 distinct anti-orbits. Their simultaneous deficit probability <=n^(−2r+o(1)) by Chernoff on the sum of comparisons, variance rn/4 and bounded fixed-r third cumulant. Hence factorial moments give Poisson(λ) at thresholds with expected orbit count→λ.

Put σ_c=sqrt(n)/2, a_N=sqrt(2 log N)−(log log N+log(4π))/(2 sqrt(2 log N)). If H is the smallest discrepancy among all transpositions, then
a_N((n/2−H)/σ_c − a_N) ⇒ Gumbel.
In the cross-pair window the expected number of anti-pair hits is O((log n)^(-1/4)): their variance is double, but only m candidates; moderate normal tail at a_N/sqrt2 gives this factor. Transpositions using the one possible fixed anti-site have variance n/4+O(1) and O(n) candidates, likewise negligible. Thus the same Gumbel law holds for the minimum over *all* transpositions, not just cross-pair types. The number of **labeled** cross-pair transpositions in a finite extreme window is asymptotically twice the Poisson count. Standard relative binomial normal tail in this range follows by Stirling and tail summation; compare the same method in [Bollobás, The distribution of the maximum degree of a random graph](https://www.sciencedirect.com/science/article/pii/0012365X80900540), not a transfer of the graph result itself.

The least degree budget creating a pair of isomorphic distinct edits using a specific transposition equals ceil(D_max/2): its discrepancy graph is K_{2,q} plus center edge; split leaves nearly equally and center edge to lighter side. Thus the exact transposition-only collision radius inherits this Gumbel law after halving and negligible integer rounding.

## 3. Transfer to uniform SC classes

Uniform pairs (labeled T,anti-automorphism π) project uniformly onto SC isomorphism classes: each class has n!/|Aut(T)| labeled boards, and each has |Aut(T)| anti maps. Tournament automorphism groups have odd order (an involution would reverse an arc). Therefore all anti-permutation cycles have length 2 or twice an odd >=3, except at most one fixed vertex; an odd cycle >1 would make an odd anti power fix >1 vertices. Let k>=6 sites lie in long cycles. Relative to a fully paired anti-involution, the number of independent edge orbits loses at least k(n-k)/3+binom(k,2)/6 >= k(n−1)/12: cross edges from long cycles have orbits size at least6, internal ones at least3. The ratio of possible such anti permutations to the number of anti involutions is <=n^(k/2) by choosing their support and arbitrary permutation there, pairing the remainder. Consequently noninvolutive pair mass is exp(−Ω(n)). Conditional on an involution, uniform compatible tournaments are exactly the planted model. All invariant asymptotic results above transfer to uniform SC classes. This proof recovers the pair-law transfer directly; it is not a claim that uniform labeled SC and uniform labeled planted boards are identical distributions.

## 4. Next structural test for general relabelings

With oriented product C_e=S_e S_{πe}, after contracting anti-edge orbits another comparison using the same two distinct bits can only come from σe, πe, or σπe. Away from endpoint-crossing exceptions (one possible partner per vertex for each unordered equality), the positive duplicates correspond respectively to vertexwise relations πσ=σπ, π²=id, and πσπ=σ (i.e. (σπ)²=id). The other reverse relations π²=σ and πσπ=id give opposite signs and thus cancellation, not variance inflation. This gives a finite set of local commutation types for a future entropy bound. We do not claim they exhaust the entropy analysis for arbitrary longer-cycle permutations.

## Replays

Exact pairwise independence of distinct external comparison products on up to six marked anti-pairs, all 70,224 small planted boards at orders4–8 with direct pair and mirror discrepancy checks, and every nonidentity involution through order10 checked against the weighted variance/commutator bounds:
```json
{"ext":{"small":[{"n":4,"independentBits":4,"checked":16,"lawPair":32,"lawCross":32},{"n":5,"independentBits":6,"checked":64,"lawPair":128,"lawCross":128},{"n":6,"independentBits":9,"checked":512,"lawPair":1536,"lawCross":3072},{"n":7,"independentBits":12,"checked":4096,"lawPair":12288,"lawCross":24576},{"n":8,"independentBits":16,"checked":65536,"lawPair":262144,"lawCross":786432}],"external":[{"v":2,"assignments":16,"events":2,"comparisons":4,"pairs":6},{"v":3,"assignments":64,"events":6,"comparisons":12,"pairs":66},{"v":4,"assignments":256,"events":12,"comparisons":24,"pairs":276},{"v":5,"assignments":1024,"events":20,"comparisons":40,"pairs":780},{"v":6,"assignments":4096,"events":30,"comparisons":60,"pairs":1770}]},"weighted":[{"n":4,"checks":9,"types":4,"largestVarianceRatio":0.125,"noncommutingParallel":0},{"n":5,"checks":25,"types":6,"largestVarianceRatio":0.25,"noncommutingParallel":0},{"n":6,"checks":75,"types":9,"largestVarianceRatio":0.3333333333333333,"noncommutingParallel":0},{"n":7,"checks":231,"types":12,"largestVarianceRatio":0.32142857142857145,"noncommutingParallel":12},{"n":8,"checks":763,"types":17,"largestVarianceRatio":0.33482142857142855,"noncommutingParallel":96},{"n":9,"checks":2619,"types":21,"largestVarianceRatio":0.3611111111111111,"noncommutingParallel":384},{"n":10,"checks":9495,"types":28,"largestVarianceRatio":0.4,"noncommutingParallel":1840}]}
```
```js
function checkPlanted(n){let m=n>>1,f=n%2,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let sig=i=>i<2*m?i^1:i,key=(i,j)=>i<j?i*n+j:j*n+i;let map=new Map,orbs=[];for(let [i,j]of E){let k=key(i,j),l=key(sig(i),sig(j));if(map.has(k))continue;let b=orbs.length;orbs.push([i,j]);map.set(k,b);map.set(l,b)}let checked=0,lawPair=0,lawCross=0,viol=0;
 for(let mask=0;mask<2**orbs.length;mask++){let S=Array.from({length:n},()=>new Int8Array(n));for(let b=0;b<orbs.length;b++){let [i,j]=orbs[b],v=(mask>>b&1)?1:-1;S[i][j]=v;S[j][i]=-v;S[sig(i)][sig(j)]=-v;S[sig(j)][sig(i)]=v}
 let D=(i,j)=>{let q=1;for(let k=0;k<n;k++)if(k!==i&&k!==j&&S[i][k]!==S[j][k])q++;return q};
 for(let i=0;i<m;i++){let q=0;for(let j=0;j<m;j++)if(j!==i&&S[2*i][2*j]===S[2*i][2*j+1])q++;if(D(2*i,2*i+1)!==1+f+2*q)throw Error("pair quotient");lawPair++}
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){if(D(2*i,2*j)!==D(2*i+1,2*j+1)||D(2*i,2*j+1)!==D(2*i+1,2*j))throw Error("cross mirror");lawCross+=2}
 checked++;
 }return {n,independentBits:orbs.length,checked,lawPair,lawCross}}
function externalPairs(v){let E=[];for(let i=0;i<v;i++)for(let j=i+1;j<v;j++)for(let t=0;t<2;t++)E.push([i,j,t]);let entries=[];for(let [i,j,t]of E){entries.push([2*i,2*j+t,t],[2*i+1,2*j+(1^t),t])}let B=1<<(2*v),cnt=Array(entries.length).fill(0),pair=entries.map(()=>Array(entries.length).fill(0));for(let m=0;m<B;m++){let vals=entries.map(([i,j,t])=>((m>>i&1)^(m>>j&1)^t));for(let a=0;a<vals.length;a++)if(vals[a]){cnt[a]++;for(let b=a+1;b<vals.length;b++)pair[a][b]+=vals[b]}}
 if(cnt.some(c=>c!==B/2))throw Error("marginal");for(let a=0;a<entries.length;a++)for(let b=a+1;b<entries.length;b++)if(pair[a][b]!==B/4)throw Error("independence");return {v,assignments:B,events:E.length,comparisons:entries.length,pairs:entries.length*(entries.length-1)/2}}
function involutionVarianceCheck(n){
 const m=n>>1,sigma=i=>i<2*m?i^1:i,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let M=E.length,idx=new Map,orbit=[],sgn=[];const key=(i,j)=>Math.min(i,j)*n+Math.max(i,j);let orbc=0;for(let e=0;e<M;e++){let [i,j]=E[e],u=key(i,j),v=key(sigma(i),sigma(j));if(!idx.has(u)){idx.set(u,[orbc,1]);if(u!==v)idx.set(v,[orbc,sigma(i)<sigma(j)?-1:1]);orbc++}let [a,b]=idx.get(u);orbit[e]=a;sgn[e]=b}
 const pi=Array(n).fill(-1);let checks=0,types=new Set(),largest=0,badSamples=0;
 function test(){let w=Array(n).fill(0),s=0,d=0,t=0,k=0;for(let i=0;i<n;i++){let j=pi[i];if(j<=i)continue;k+=2;if(j===sigma(i)){s++;w[i]=w[j]=.5}else if(pi[sigma(i)]===sigma(j)){w[i]=w[j]=.5;d+=.5}else{w[i]=w[j]=1;t++}}if(!k)return;let W=s/2+d+t,good=pi.map((x,i)=>pi[sigma(i)]===sigma(x));let U=new Map,done=new Set(),rawBase=0,parBound=0,exactMean=0;for(let [i,j]of E){let a=pi[i],b=pi[j],u=key(i,j),v=key(a,b);if(done.has(u))continue;done.add(u);done.add(v);let weight=(w[i]+w[j])*(u===v?.5:1);if(!weight)continue;let [x,xs]=idx.get(u),[y,ys]=idx.get(v);ys*=a<b?1:-1;if(x===y){exactMean+=weight*(1-xs*ys)/2;continue}exactMean+=weight/2;let z=x<y?`${x},${y}`:`${y},${x}`,entry=U.get(z)||[];entry.push({coef:-weight*xs*ys/2,edges:[[i,j],[a,b]]});U.set(z,entry);rawBase+=weight*weight/4}
 let V=0,parallel=0;for(let es of U.values()){if(es.length>2)throw Error("orbit degree");V+=es.reduce((a,b)=>a+b.coef,0)**2;if(es.length===2){parallel++;for(let o of es)for(let [i,j]of o.edges){if(!(good[i]&&good[j])&&!(sigma(pi[sigma(pi[i])])===j&&sigma(pi[sigma(pi[j])])===i))throw Error("parallel commutator");parBound+=o.coef*o.coef}}}
 if(V>rawBase+parBound+1e-8||exactMean<W*(n-2)/2-1e-8||V>n*W/2+k+1e-8)throw Error("variance envelope");checks++;types.add([s,d,t].join(","));largest=Math.max(largest,V/(n*W));if(parallel&&t)badSamples++}
 function rec(i){while(i<n&&pi[i]>=0)i++;if(i===n){test();return}pi[i]=i;rec(i+1);pi[i]=-1;for(let j=i+1;j<n;j++)if(pi[j]<0){pi[i]=j;pi[j]=i;rec(i+1);pi[i]=pi[j]=-1}}rec(0);return {n,checks,types:types.size,largestVarianceRatio:largest,noncommutingParallel:badSamples}
}
console.log([4,5,6,7,8].map(checkPlanted));
console.log([2,3,4,5,6].map(externalPairs));
console.log([4,5,6,7,8,9,10].map(involutionVarianceCheck));
```
