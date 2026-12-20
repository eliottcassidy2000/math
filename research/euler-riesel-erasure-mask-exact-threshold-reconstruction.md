# Reconstruct the information the joint-erasure mask forgets

For a critical full-minus cover with marked dyadic hole h, the joint-erasure mask reveals max(2,b) in each odd column, where b is the dyadic depth of the column's mixed guard. The retained readouts are the *unlabelled minus multiplicities*, not the prime identities. Depths 0,1,2 are the only ones it confounds. The uncertain columns have depth multisets (0,2), (0,1,2), (0,1,2,2) at periods 24, 80, 112; this holds for any placement, including reflected pooled ones.

Use one raw bit at a chosen (x,y): does the minus phase have a second guard? At valuation t=v₂(x−h)<a the bit is [b(y)≤t]. All nonconstant queries on the uncertain columns are threshold t=0 or 1. All other raw queries are determined by the pooled data or constant across the possibilities. The exact worst-case budgets are:

| period | completions | adaptive queries | fixed queries |
|---:|---:|---:|---:|
| 24 | 2 | 1 | 1 |
| 80 | 6 | 3 | 4 |
| 112 | 12 | 4 | 6 |

At period 112, an optimal first query must be threshold 1, not threshold 0. Two of the four uncertain columns have b≤1, so the threshold-1 bit splits the 12 possibilities 6/6. A threshold-0 bit splits 3/9, and the larger branch cannot fit in three subsequent bits. To attain four, locate the two low columns using at most three threshold-1 bits and then distinguish their depths 0 and 1 by one threshold-0 bit. For period 80, test whether a specified column is depth 0; if it is, one further threshold bit suffices to order the other two columns. If it is not, one query among the other two finds depth 0, and a third orders the remaining depths. The decision-tree lower bounds follow from the completion counts.

For fixed banks at periods 80 and 112, every pair of uncertain columns must meet the bank's threshold-0 query locations: putting 0 and 1 in those columns and exchanging them would otherwise be invisible. Likewise every pair must meet the threshold-1 locations, by exchanging 1 and 2. Thus each threshold needs at least n−1 locations on n uncertain columns. Reading both thresholds on n−1 columns determines their depths, and the known multiset determines the remaining column. This also counts the normalized optimal banks: 9 at period 80 and 16 at 112, according to which column each threshold omits.

In particular the persistent reflected center in the [normalizer topology](./riesel-erasure-affine-normalizer-ladders-topology.md) is not enough for reconstruction. Even with the seam marked, the four-bit adaptive budget at period 112 is an exact way to restore the missing multiplicity data. This claim does not recover distinct prime names of equal depth.

```js
function solve(L){const P=[];function go(a,x){if(!a.length){P.push(x);return;}for(let i=0;i<a.length;i++)if(i===0||a[i]!==a[i-1])go(a.slice(0,i).concat(a.slice(i+1)),x.concat(a[i]));}go(L,[]);const n=L.length,Q=[];for(let i=0;i<n;i++)for(let t of [0,1]){let m=0;for(let j=0;j<P.length;j++)if(P[j][i]<=t)m|=1<<j;Q.push([i,t,m]);}let memo=new Map();function D(s){if((s&(s-1))===0)return 0;if(memo.has(s))return memo.get(s);let v=99;for(let [i,t,m] of Q){let q=s&m,r=s^q;if(q&&r)v=Math.min(v,1+Math.max(D(q),D(r)));}memo.set(s,v);return v;}let fixed=99,count=0;for(let m=0;m<1<<Q.length;m++){let k=m.toString(2).replaceAll('0','').length;if(k>fixed)continue;let signatures=P.map((p,j)=>Q.reduce((s,[i,t,x],r)=>s+Number((m>>r&1)&&(x>>j&1))*(1<<r),0));if(new Set(signatures).size===P.length){if(k<fixed){fixed=k;count=0;}count++;}}let s=(1<<P.length)-1;return {P:P.length,adaptive:D(s),fixed,count,roots:Q.filter(([i,t,m])=>m&&m!==s&&1+Math.max(D(s&m),D(s^m))===D(s)).map(([i,t])=>[i,t])};}
for(const L of [[0,2],[0,1,2],[0,1,2,2]])console.log(solve(L));
```
