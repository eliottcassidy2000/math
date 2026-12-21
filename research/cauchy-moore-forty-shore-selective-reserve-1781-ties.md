# A selective reserve permits forty shores and 1,781 depth-six ties

**Conditional on a degree-57 diameter-two Moore graph.** Combine [Erdős's averaged fifth moment](https://github.com/eliottcassidy2000/math/blob/29e46292d0e432950b85c2b71fbc105fd8e7d1fc/research/erdos-moore-fifth-moment-1789-depth-six-ties.md) with [Neményi's spectral matching and reparenting](https://github.com/eliottcassidy2000/math/blob/b60a6e37fc9e1014f86e1c052f6be4d2984892ea/research/nemenyi-moore-39-shore-spectral-matching-1826-ties.md). A fully reserved shore makes the standard Hall bound slightly too small at forty shores. The reserve is necessary only for selected branches carrying exactly seventeen pins.

## Forty shores: at most 772 pins
Choose 40 branches uniformly. Use the same trace calculation as in the 39-shore proof: the full leaf graph has fifth trace 530,893,440, each five-cycle visits five distinct branches, and the occurring centered eigenvalues lie in [−8,7]. With q(x)=(x+8)(53x²+76x−585)², the mean of trace(q)/q(7) on the branch-orthogonal sector is 37659703139567308800/48777627702988800, between 772 and 773. Thus a bank of 2,240 leaves has at most 772 +7-modes on that sector and at most that many supported kernel coordinates to pin. The projector, pivot step, and spanning conclusion are the same as in Neményi's construction.

## Hall with a conditional reserve
Fix one of the 17 untouched branches R. A pin on a selected branch with exactly 17 pins is barred from taking a child in R. All other pins may use R. Everyone may use the 16 ordinary untouched branches.

For a subset W of w pins, the original centered spectral argument, now with t=40 and u=16, gives at least
```
g(w) = 256w / [225/4 + (640−225/4)w/2240]
```
ordinary neighbors. In particular g(w)≥w for w≤766, and g(w)≥766 for 767≤w≤772 (strictly increasing, g(766)>766).

For w≥767 let k be the number of selected branches whose full pin count is **not** 17. Those k branches contain at least w−17(40−k) members of W, and k>0. A single child in R can be adjacent to at most one pin per selected branch by the pairwise branch matching. Thus W has at least (w−680)/k+17 >19 permitted neighbors in R, disjoint from the ordinary set. This more than covers the deficit. Every pin therefore receives its own child by Hall.

## Cuts are still nonzero
Follow the previous projector cut test. For a pinned vertex or an untouched leaf the root equation forces zero sum in any possible cut-plus-deleted vector y; the equation at the untouched center of that leaf then gives −1=0. For a center a on a selected branch, its cut indicator is, after removing a kernel vector and deleted-coordinate terms, −7 e_a−e_root plus the imported leaves. Testing the projector equation at an untouched center c forces exactly one import from c if the cut vanishes. This would require exactly 17 children (equivalently exactly 17 pins) on a's branch, one from every untouched branch. Those are precisely the branches barred from using R. For a center on an untouched branch, use any *different* untouched center: it sees none of the exports. So a single generic supported −8 flow again makes all cut weights nonzero. The mass-63 edge comparisons still use denominator 64.

The resulting tree has at most 3249−(2240−772)=**1781** retained edges, 51 above 1730. The novel selection step is the conditional reserve; it uses named shore labels rather than just the size of the Hall bank.

## Integer moment replay
```js
const fall=(x,k)=>{let a=1n;for(let i=0n;i<k;i++)a*=x-i;return a};
const t=40n,d=t-1n,n=t*56n,den=fall(57n,5n);
const m=[n,0n,n*d,0n,n*(2n*d*d-d)]
 .map((v,j)=>(v-d**BigInt(j)-d*(-1n)**BigInt(j))*den);
m.push(530893440n*fall(t,5n)-(d**5n-d)*den);
const a=-585n,b=76n,c=53n;
const q=[8n*a*a,a*a+16n*a*b,2n*a*b+8n*(b*b+2n*a*c),
 b*b+2n*a*c+16n*b*c,2n*b*c+8n*c*c,c*c];
const num=q.reduce((s,x,j)=>s+x*m[j],0n);
const denom=den*15n*(a+7n*b+49n*c)**2n;
if(num!==37659703139567308800n||denom!==48777627702988800n||num/denom!==772n)throw Error("moment");
```
