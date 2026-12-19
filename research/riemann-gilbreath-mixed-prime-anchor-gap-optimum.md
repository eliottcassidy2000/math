# Gilbreath colored-wall source reads: mixed optimum 136

On the first 8,192 prime half-gaps with measured mod-8 colors, source cap 36 and prime 3 known, [Hardy's block-anchor observer](https://github.com/eliottcassidy2000/math/blob/b881ce5040e62e9ab94b31ab4d3a2137ddd22116/research/hardy-gilbreath-colored-wall-exact-prime-anchor-budget.md) needs 160 additional anchors after [orientation filtering](https://github.com/eliottcassidy2000/math/blob/4396b1fc349fddddd57ba8f8adfad9aa0daa4b3c/research/gilbreath-residue-toll-orientation-gated-bound.md). If an anchor or an individual gap read each costs one, the exact mixed optimum for those allowances is 136. One optimum uses 111 anchors and 25 individual gap reads, including one gap past the last anchor.

Write q_i=(g_i−m_i)/8 where m_i is the least positive representative, B_i for the reverse allowance in these coordinates, and C_i for the source cap. A position is dangerous if C_i>B_i. The two boundary anchors give the block excess Q=Σq_i. Exact gap readings subtract their q_i from Q. As in Hardy's argument, an unread position's exact maximum given the remaining sum and independent quotas is min(C_i,Q_remaining): allocate the rest of the excess among the other unread positions.

For a trial residual threshold t, read all dangerous positions with B_i<t. Then if needed read other positions in decreasing order of q_i until the remaining excess is at most t. This is cheapest for that threshold, since the largest q_i remove the most mass for any given number of readings. Minimize over the finite dangerous allowances, and the option of reading every dangerous site with no additional restriction on the remaining excess. This is exact: any successful read set with a dangerous unread site can be tested at the smallest allowance among its dangerous unread sites, and all other successful sets are counted by the unrestricted option.

Let dp[j] be the optimum cost reaching the anchor after gap j−1. Take the minimum of dp[i]+1+blockPrice(i,j) over earlier anchors i. After the last anchor, read just the dangerous gaps individually. Trimming a last anchored block immediately after the last dangerous position, if it reaches farther, preserves validity and cost: there are fewer constraints and the unread excess cannot grow. Thus the minimization need not try later endpoints. This is an offline optimum within the stated model, not a lower bound on other observers with joint constraints.

## Reproduction

Take q, need, allowed and K from Hardy's directed replay above. The block DP below gives the exact result (zero-based gap addresses). An unbounded residual threshold is represented separately by mand[4], since dangerous allowances are at most three here.

```js
const end=need.lastIndexOf(1)+1,remain=new Int16Array(end+1);
for(let i=end-1;i>=0;i--)remain[i]=remain[i+1]+need[i];
const dp=new Int16Array(end+1).fill(30000), left=new Int16Array(end+1), g=new Int16Array(end+1);
dp[0]=0;
for(let j=1;j<=end;j++){
 const sum=new Int16Array(5),mand=new Int16Array(5),cs=new Int16Array(25);
 for(let i=j-1;i>=0;i--){
  const v=q[i],b=need[i]?allowed[i]:4;
  for(let t=0;t<=4;t++){if(b<t)mand[t]++;else{sum[t]+=v;cs[5*t+v]++;}}
  if(dp[i]+1>=dp[j])continue;
  let best=mand[4];
  for(let t=0;t<4;t++){
   let cost=mand[t],e=sum[t]-t;
   for(let v=4;e>0&&v>=1;v--){
    const n=Math.min(cs[5*t+v],Math.ceil(e/v));e-=n*v;cost+=n;
   }
   best=Math.min(best,cost);
  }
  if(dp[i]+1+best<dp[j]){dp[j]=dp[i]+1+best;left[j]=i;g[j]=best;}
 }
}
let last=0;
for(let j=1;j<=end;j++)if(dp[j]+remain[j]<dp[last]+remain[last])last=j;
let anchors=0,gaps=remain[last];
for(let j=last;j;j=left[j]){anchors++;gaps+=g[j];}
if(end!==4091||last!==4012||anchors!==111||gaps!==25||
   dp[last]+remain[last]!==136)throw Error("unexpected replay");
console.log({anchors,gaps,total:anchors+gaps});
```
