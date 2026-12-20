# Prime wheel blocks all 192 minimum parity switches at fixed endpoints

The [exact parity kernel](https://github.com/eliottcassidy2000/math/blob/05cedf24589cf208d29580a4a445abb25e2b8ed3/research/shannon-gilbreath-exact-seed-parity-kernel-minimum-global-switch.md) gives 192 minimum nonzero raw-parity masks for the 262,144-gap row-110 seed, each with 4,096 parity changes. [Cauchy's integer echo census](https://github.com/eliottcassidy2000/math/blob/299a42e43e8d26c8a44054b39a757224ea62b0fe/research/cauchy-gilbreath-row110-missing-parity-rank-and-integer-echoes.md) shows some of the parity masks even lift numerically, but not with prime endpoints. Here there is a stronger certificate:

**On the prime prefix 3 through 3,681,151, every one of the 192 minimum parity masks is impossible for a positive-integer alternative tape with the same endpoints, all other raw gap magnitudes fixed, and only the single prime test 7.** The smallest lower bound on the necessary half-gap sum change is +5,660. Tests 3 and 5 together force at least +50,190.

Moreover, if arbitrary additional even changes to other gaps are permitted, but the same endpoints and prime tests are retained, the joint test {3,5,7,11} forces at least **1,739 additional changed magnitudes**, beyond the 4,096 parity-flipped positions. This means at least 5,835 raw gap changes in total, with no upper bound assumed on positive alternative heights. If all parity-flipped gaps change by ±1, the single test 3 requires at least **2,047 additional changes**. These are necessary conditions for the minimum parity masks, not exclusions of every conceivable larger parity mask or of every same-parity gap rearrangement.

## Segment residue debt

Write g_j for the true half-gaps, numbered from zero, and let J be the marked parity-changing positions. All minimum masks repeat two positions from one residue mod32 every 128. Define a displacement s_j equal to the cumulative change in half-gaps through marked position j. If no other magnitudes are edited between two consecutive marked positions j<k, then all original primes P[j+2],...,P[k+1] in that segment are translated by 2s_j in the new tape.

For an odd test prime q, if that reference segment contains every nonzero residue mod q, a translated prime candidate can avoid divisibility by q only if s_j=0 mod q. We use only segments sufficiently far from the left endpoint that the alternative candidates must exceed q (positive half-gaps make them grow at least two at every step). Segments near the start and missing end segments are conservatively left unconstrained.

At a marked site j, let M_j be the product of test primes for which both neighboring segments have full nonzero residue coverage. Then the individual change delta_j=s_j-s_previous is an odd multiple of M_j. Positivity of the new gap forces
    delta_j >= f(g_j,M_j),
where f(g,M) is the smallest odd multiple of M that is >=1-g. Equivalently set k=floor((g-1)/M), subtract one if k is even; if k>=1 use -k M, otherwise use M. The exact endpoint requires sum delta_j=0. Thus a positive total debt excludes that parity mask even for arbitrarily large positive changes.

The minimum lower debts across the 192 masks are:
- {3}: -13682 (positive on 0 masks).
- {5}: -4812 (positive on 0 masks).
- {3,5}: 50190 (positive on 192 masks).
- {7}: 5660 (positive on 192 masks).
- {3,7}: 79606 (positive on 192 masks).
- {5,7}: 141526 (positive on 192 masks).
- {3,5,7}: 428070 (positive on 192 masks).
- {11}: 20174 (positive on 192 masks).
- {3,11}: 112742 (positive on 192 masks).
- {5,11}: 191876 (positive on 192 masks).
- {3,5,11}: 584996 (positive on 192 masks).
- {7,11}: 269536 (positive on 192 masks).
- {3,7,11}: 818030 (positive on 192 masks).
- {5,7,11}: 1364646 (positive on 192 masks).
- {3,5,7,11}: 4094156 (positive on 192 masks).
This is a lower bound rather than an exact minimum among all wheel-compliant tapes. For the single tests 3 and 5, one can realize the endpoint condition in the isolated parity-change model at phase (63,95): the min-plus recursion on the cumulative residue gives minimum -13,674 and -4,800 respectively, both multiples of 2q. Increasing one marked correction by multiples of 2q reaches zero while preserving positivity and the single-prime residue tests. This does not guarantee the numeric seed.

## Charging additional even edits without pretending they are absent

When other raw magnitudes are allowed to change, a segment containing at least one such edit can no longer impose its constant translation constraint. Conservatively discard both adjacent marked-site divisibility constraints entirely. Let L_j=f(g_j,M_j)-f(g_j,1)≥0 be the loss of debt if that marked constraint is discarded, and E_i=2 floor((g_i−1)/2) the largest possible downward even edit at an unmarked site. A newly edited site in segment (j,k) can spend at most E_i of additional negative height and, on the first such edit in that segment, at most L_j+L_k of debt. We deliberately overcount a marked constraint if both adjacent segments are disrupted, so the resulting lower bound remains sound.

Within each segment, assign the largest E_i the extra L_j+L_k credit and retain the other E_i values. These are decreasing marginal credits; for any number of edits, the sum of the largest that many marginals is an upper bound on the debt that can be avoided. Combine all segments and the unmarked prefix/suffix, sort the marginals globally, and find the first count whose sum reaches the original positive debt. This yields the uniform necessary extra-edit floors:
- {7}: 88 additional even edits (limiting phase 63,95).
- {3,5}: 634 additional even edits (limiting phase 43,107).
- {3,5,7}: 1659 additional even edits (limiting phase 63,95).
- {3,5,7,11}: 1739 additional even edits (limiting phase 59,91).
- {3,5,7,11,13}: 1204 additional even edits (limiting phase 14,46).
- {3,5,7,11,13,17,19,23,29,31}: 21 additional even edits (limiting phase 20,52).
Use the strongest of these independently valid bounds (the marginal overcount can make a larger panel's relaxed estimate weaker). In particular the first four odd primes {3,5,7,11} give 1739.

For ±1 parity-changing edits, both neighboring segments covering the two nonzero classes mod 3 prohibit the edit unless at least one of those segments itself receives an extra edit. Along the ordered marked positions, an additional edit can cover at most two consecutive forbidden marked positions. The exact minimum edge-cover count of the forced vertices is obtained by pairing consecutive forced vertices greedily, leaving singletons where needed. All 192 masks have either 4093 or 4094 forced sites and require exactly 2047 adjacent-segment covers. This gives a sharper extra-edit lower bound for the nearest-height switch.

## Replay of the endpoint debts and extra-edit floors

```js
const N=262144,S=new Uint8Array(3800000),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let j=p*p;j<S.length;j+=p)S[j]=1}
if(P.at(-1)!==3681151)throw Error("sieve");
const raw=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),E=raw.map(x=>2*Math.floor((x-1)/2)),baseHist=new Int32Array(100);for(let e of E)baseHist[e]++;
const Q=[3,5,7,11,13,17,19,23,29,31],panels=[1,2,4,3,7,15,31,1023];let best=panels.map(()=>[Infinity]),min=panels.map(()=>Infinity),positive=panels.map(()=>0),covers=[];
function seg(a,b){let m=0;for(let i=0;i<Q.length;i++){let p=Q[i],v=0;if(a+2<p)continue;for(let j=a+2;j<=b+1;j++)v|=1<<(P[j]%p);if((v>>>1)===2**(p-1)-1)m|=1<<i}return m}
for(let r=0;r<32;r++)for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){let R=[r+32*a,r+32*b],J=[];for(let j=R[0];j<N;){J.push(j);let k=j%128;j+=k===R[0]?R[1]-R[0]:128+R[0]-R[1]}let masks=[],es=[],h=baseHist.slice();for(let i=0;i<J.length;i++){let j=J[i];h[E[j]]--;if(i+1<J.length){masks.push(seg(j,J[i+1]));let v=0;for(let z=j+1;z<J[i+1];z++)v=Math.max(v,E[z]);es.push(v);}}
let forced=[];for(let i=0;i<J.length;i++)if((masks[i-1]||0)&(masks[i]||0)&1)forced.push(i);let cover=0;for(let i=0;i<forced.length;i++){if(forced[i+1]===forced[i]+1)i++;cover++}covers.push(cover);
for(let q=0;q<panels.length;q++){let panel=panels[q],loss=[],surplus=0;for(let i=0;i<J.length;i++){let j=J[i],M=1,m=(masks[i-1]||0)&(masks[i]||0)&panel;for(let z=0;z<Q.length;z++)if(m>>z&1)M*=Q[z];let k=Math.floor((raw[j]-1)/M);if(k%2===0)k--;let l=k>=1?-k*M:M,free=1-raw[j];if(!(free&1))free++;surplus+=l;loss.push(l-free)}
min[q]=Math.min(min[q],surplus);positive[q]+=+(surplus>0);if(surplus<=0){best[q]=[0,R,surplus];continue}
let H=new Map;for(let i=0;i<h.length;i++)if(h[i])H.set(i,h[i]);for(let i=0;i<es.length;i++){let v=es[i],g=v+loss[i]+loss[i+1];H.set(v,(H.get(v)||0)-1);H.set(g,(H.get(g)||0)+1)}
let k=0,budget=surplus;for(let [g,c] of [...H].sort((a,b)=>b[0]-a[0])){if(c<=0||g<=0)continue;if(g*c>=budget){k+=Math.ceil(budget/g);budget=0;break}k+=c;budget-=g*c}
if(budget>0)k=Infinity;if(k<best[q][0])best[q]=[k,R,surplus];
}}
console.log({min,positive,best,cover:[Math.min(...covers),Math.max(...covers)]});
```

The segment mechanism is the same prime-position wheel used in the [period-four coarse endpoint seams](https://github.com/eliottcassidy2000/math/blob/cb285fdf33788c06998619f77ab7aa494c9b0ec2/research/fermat-gilbreath-period-four-coarse-endpoint-certified-seams.md), now applied to a periodic parity-code mask rather than periodic raw heights. It also refines the [all-distance two-edit wheel](https://github.com/eliottcassidy2000/math/blob/1e8e79f2dac05d8600a6d32644f87fce435806a0/research/lagrange-gilbreath-global-two-edit-wheel-beyond-radius-twelve.md), because each translated segment imposes a named modular debt instead of being rejected outright. This is a finite arithmetic restriction on prime candidates preserving endpoints and a minimum parity mask, not an infinite prime-wall theorem.
