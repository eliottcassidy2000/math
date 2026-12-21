# Compressing equal-quota rows and an optimistic 2,894-column witness

[Littlewood's 118-layer plan](https://github.com/eliottcassidy2000/math/blob/0ad3c92d4f171afec13eb4195fcc62247d499f84/research/littlewood-gilbreath-pascal-quota-sorting-and-actual-counterexample.md) left 2,866 columns unexcluded by the optimistic Pascal ledger. [Neményi's actual replay](https://github.com/eliottcassidy2000/math/blob/af3bef77b0ddec9169d7f4f7e27e0a588c018d81/research/nemenyi-gilbreath-2780-uneven-terminal-height-quotas.md) certified 2,780 for that plan. A different positive quota composition of 8,191 leaves **2,894** unexcluded in the full optimistic ledger; the exact finishing times at columns 2,894 and 2,895 are 4,692,356 and 4,695,407. The actual tape has not been replayed for this plan. Together with [Shannon's universal 2,901 ceiling](https://github.com/eliottcassidy2000/math/blob/61fdd6b3ad48dcbd44fb447329ac64475866be70/research/shannon-gilbreath-arbitrary-quotas-universal-row-path-ceiling-2901.md), this brackets the best optimistic width between 2,894 and 2,901.

## One scan for any number of equal rows

Let g(j,q) be the earliest window whose covering radius can pay quota q with an optimal baseline, and let S_q(j)=Σ_{x=0}^j g(x,q), S_q(−1)=0. Suppose T is the finishing-time vector above a block of n equal quotas q. At exit column j, exactly
```
T_new(j) = S_q(j)+(n−1)g(j,q) + max_{0≤i≤j}[T(i)−S_q(i−1)].
```
To see this, fix the entry column i. Every path through the block visits each column i,…,j at least once. The n−1 additional visited cells come from vertical moves. Since g is independent of the row and nondecreasing in column, the best path puts all those moves at j, which is possible. Now maximize over entry. A running prefix maximum computes the whole transform in one column scan. The optimizing entry can be kept as a separate witness if the bottleneck path matters.

Once the individual g values are tabulated, this gives complexity O(w times the number of distinct positive quotas) for sorted compositions, instead of O(w times the number of layers). There is no assumption that locally extremal parity baselines are compatible on the actual source. Sorting is justified only in this optimistic ledger, as Littlewood showed.

The reproducible witness below has 168 layers. Its digits give the multiplicity of each quota 1 through 107. Both the compressed recurrence and the original uncompressed max-plus recurrence give the same finishing times. The plan was found by bounded split/merge and quota-transfer moves from Littlewood’s starting composition; neither the search nor the displayed witness is claimed optimal.

```js
const multiplicities="31114512111102242142042131401225021100331110121140023600031141351201122302022221302210100202211131210210011";
const groups=[...multiplicities].map((x,i)=>[i+1,+x]).filter(([,c])=>c);
const quotas=groups.flatMap(([q,c])=>Array(c).fill(q));
if(quotas.length!==168||quotas.reduce((a,b)=>a+b,0)!==8191)throw Error('quota');
function rad(j,L){
 if(L<=0||j>=L)return 0;
 if(j===0)return L;
 const R=2**Math.ceil(Math.log2(j)),h=R/2,k=Math.floor(L/R),r=L%R;
 const base=Math.floor(k/2)*R+(k%2)*r;
 if(j===R)return base;
 return base+rad(j-h,k%2?Math.max(0,h-r):Math.max(0,r-h));
}

const W=2895;
let T=new Int32Array(W).fill(16),U=new Int32Array(W);
for(const [q,n] of groups){
 let S=0, M=-Infinity;
 for(let j=0;j<W;j++){
  let lo=j+q-1,hi=j+2*q-1;
  while(hi-lo>1){let z=(hi+lo)>>1;if(rad(j,z)<q)lo=z;else hi=z;}
  M=Math.max(M,T[j]-S); S+=hi;U[j]=S+(n-1)*hi+M;
 }
 [T,U]=[U,T];
}
if(T[2893]!==4692356||T[2894]!==4695407)throw Error('deadline');
console.log(T[2893],T[2894]);
```

This is a candidate for the actual prime-derived tape but not a proof of 2,894 actual cooled appends. It is also not a ceiling for [the nonrestarting suffix ledger](https://github.com/eliottcassidy2000/math/blob/6a8e1f72a33a77bc7ed05dd497ce0ce74abd6ce0/research/gauss-gilbreath-suffix-charge-overlapping-height-ledger.md), which preserves correlations across successive cap drops.
