# Fresh one-lie observers beyond MDS: a full-support margin

The [minimal-phase mixed-fault theorem](https://github.com/eliottcassidy2000/math/blob/5870c6196da796b3dc33cd073b923999ff4944c5/research/project11-minimal-phase-mixed-faults-mds-regime.md) gives a Singleton lower bound and Reed–Solomon attainment when enough short MDS labels exist. An adaptive bank reaches that same bound in a much larger range, **even when a fixed bank provably cannot attain it**. The margin comes from fresh full-support checks in the basis that actually survived the erasures.

In the full projective family over F_q, let d≥2, q≥3 and h=r+1. Against one wrong reply and s erasures, if
```
s ≤ (q−1)^(d−1)−2,
```
the exact adaptive price is **(r+1)(d+s+2)**. More than one field phase per slope is needed physically, but no repeated label is required. Already q=3,d=3,s=1 or 2 lies beyond any fixed MDS bank. In general a fixed bank cannot attain the same bound when s≥q−2: shortening an MDS code at d−2 coordinates would leave a rank-two MDS bank with s+4 projective directions, exceeding q+1.

## Construction at the level of completed labels

Allocate all r+1 phases of a label when it is chosen; drop the label on any erased reply. Each dropped label costs at most r+1 physical probes and consumes an erasure; each corrupt reply causes at most one erroneous apparent slope. First keep choosing unused covectors outside the span of the successfully read covectors, until d have survived. This is possible: even a hyperplane leaves q^(d−1) labels outside it, more than s, and every queried success before this point is in the current span.

Use those d independent covectors as coordinates. If at least two apparent readings are nonzero, reject. For the remaining two cases:
- **All zero.** Use two distinct fresh successful covectors with full support in this surviving basis, rejecting iff both answers are nonzero. The zero input has at most one lie, whereas a nonzero input must be a singleton whose nonzero coordinate was already masked by the lie. Both fresh true answers are nonzero on that singleton. There are exactly (q−1)^(d−1) full-support projective labels, none in the basis, so even all s erasures cannot remove all but one.
- **Singleton at j.** The zero input has spent its lie, so any new nonzero answer certifies departure. First use a successful full-support covector L, normalized at j. Choose the second covector normalized at j and differing from L at every other coefficient. There are (q−1)^(d−1) such choices (zero coefficients are allowed). At most one of them is a basis vector, namely the j-th; L itself is excluded automatically. Thus after at most s erasures there is an available fresh choice. A nonzero input consistent with the initial transcript differs from its singleton at no more than one coordinate. If that coordinate is not j, the difference of the two read rows detects it. If it is j, either the input is zero or the first read detects it. No tail fault could mask a genuinely altered nonzero input in these cases, because altering the basis report consumed its error. If the basis report on a departing input was already truthful, then both new truthful answers are nonzero and cannot both be hidden by one fault.

Counting d basis successes, at most two further successes and at most s drops proves the upper bound. The [label-completion lower bound](https://github.com/eliottcassidy2000/math/blob/5870c6196da796b3dc33cd073b923999ff4944c5/research/project11-minimal-phase-mixed-faults-mds-regime.md#lower-bound-the-nuisance-can-delay-every-error-until-completion) is identical. This does not assume the chosen directions would have formed an MDS bank on every branch.

## Exact small-field stress test, including the first lost Singleton step

On the full plane of 13 ternary labels in dimension three, the slope-query budgets are:
```
s visible erasures       0  1  2  3  4  5  6
adaptive with one lie    5  6  7  9 10 11 12
fixed with one lie       6  7  8  9 11 12 13
```
Multiply every entry by r+1 for raw phase cost. Feasibility ends after s=6 by the full-bank distance 9. The adaptive label game is exact for raw probes, not just an upper bound: an adversary can hide all slope information until the last phase of each label, simulate a permitted scalar lie or erasure on that phase, and thereby force as many completed labels as the finite game lower bound. Conversely implementing any label player by full interpolation costs no more than r+1 per decision step.

The small minimax replay below maintains sets A,B of candidate vectors using no error and one error respectively. A zero candidate with remaining lie budget and a departure candidate with remaining lie budget can couple any final s erased and up to the sum of their remaining unspent lies non-erased answers. The simple mixed-hypothesis cutoff in the program is therefore a valid prune, not an approximation.

```js
const P=[],V=[];
for(let j=0;j<27;j++){
 let b=j,w=[];for(let i=0;i<3;i++){w.push(b%3);b=Math.floor(b/3);}
 V.push(w);if(w.find(Boolean)===1)P.push(w);
}
const F=(1n<<27n)-1n,N=F^1n,full=(1<<13)-1;
const Q=P.map(a=>{
 const row=[0n,0n,0n];
 V.forEach((x,i)=>{row[a.reduce((s,v,j)=>s+v*x[j],0)%3]|=1n<<BigInt(i);});
 return row;
});
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const cache=new Map;
function win(A,B,mask,s,k){
 const U=A|B;
 if(!(U&1n)||!(U&N))return true;
 k=Math.min(k,pc(mask));
 const spare=+(!!(A&1n))+ +(!!(A&N));
 if(k<=s+spare)return false;
 const id=[A,B,mask,s,k].join();if(cache.has(id))return cache.get(id);
 for(let j=0;j<13;j++)if(mask>>j&1){
  const R=mask^(1<<j);
  if(s&&!win(A,B,R,s-1,k-1))continue;
  if(Q[j].every(cell=>win(A&cell,(B&cell)|(A&(F^cell)),R,s,k-1))){
    cache.set(id,true);return true;
  }
 }
 cache.set(id,false);return false;
}
const adaptive=[5,6,7,9,10,11,12], fixed=[6,7,8,9,11,12,13];
const covers=V.slice(1).map(x=>P.reduce((s,a,j)=>s|((a.reduce((u,v,i)=>u+v*x[i],0)%3?1:0)<<j),0));
for(let s=0;s<=6;s++){
 if(!win(F,0n,full,s,adaptive[s])||win(F,0n,full,s,adaptive[s]-1))throw Error(["adaptive",s]);
 let m=99;for(let mask=0;mask<=full;mask++)if(covers.every(c=>pc(c&mask)>=s+3))m=Math.min(m,pc(mask));
 if(m!==fixed[s])throw Error(["fixed",s,m]);
}
```

Archive transfers: [full-support comparison gluing](https://github.com/eliottcassidy2000/math/commit/3da586446946638cbbe1259b3f5ede4f38a4e154) emphasizes that support in the surviving named frame matters; [the tetrahedral mixture decoder](https://github.com/eliottcassidy2000/math/commit/2ac2c9c9a12a979d133af8c64173438e958fefda) is a separate model where feedback selects which full-support report is useful; [the rank-two rectangle census](https://github.com/eliottcassidy2000/math/blob/a5a99a0037d24e64c41728b3e3bbc2f16bb4ab2f/research/project11-rank-two-calibration-two-candidates-optimal-bank-census.md) shows the opposite rank-two case, where the MDS bank already reaches the optimal mixed price throughout its feasible range. No statement about hidden coefficients in the original Lean proof follows from these finite chart results.
