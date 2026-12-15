# Distinct pooled reports: the mod-192 one-lie cost is 6 → 5 → 5

In the five-band mod-192 fixture, bands 0,2,4 pass and 1,3 fail. [Paired reports with repeats](https://github.com/eliottcassidy2000/math/blob/df384ecc7c73bc46bfe848a8203e6f12fb0eaa21/research/gilbreath-mod192-pooled-two-batches-one-lie.md) have costs 6 fixed, 4 in two batches, 4 fully adaptive. In the canonical alphabet on four named cuts plus the exterior dummy, each of the ten pair reports may instead be used **at most once per branch**. This is not physical-label freshness; different reported pairs may reuse a cut. The exact costs for one returned-bit lie are then **six fixed, five in two batches, five fully adaptive**.

## Optimal strategy with one round of feedback

Open with [1,2] and [2,3], using the orientation “inside the interval means one.” Read the following three distinct intervals according to the first pair's replies in the order given:
```
00 : [0],   [0,3], [1,3]
10 : [0],   [0,1], [1]
01 : [0,2], [0,3], [3]
11 : [0,1], [0,2], [2].
```
Keep those bands with at most one disagreement in the five answers. All survivors have one verdict. In each branch every pair report is distinct even after quotient by complement. For the last batch, the exact requirement is that each still-possible opposite pair differs in more than the sum of its two residual lie budgets. The two Hamming balls are disjoint exactly under that inequality, giving both the strategy check and the test for any other final batch. This is the only winning first pair of distinct reports for a total budget of five; no split of one-plus-four, three-plus-two, or four-plus-one works. The known distinct fixed K₄ bank gives six, and summing the degree requirements at the four changing cuts proves the lower bound.

## Exact exhaustive certificate for the fully adaptive lower bound

Each state contains the five residual lie budgets (−1 means eliminated) and the bit mask of used basis-pair reports. The recursion tries each unused report and both possible answers. This is a complete finite search because the ten report bits are exactly the proper contiguous interval bits modulo complement. A constant report cannot help. Freshness here excludes repeating a report with its output flipped, since this uses the same pair.

```js
const Q=[];
for(let l=0;l<5;l++)for(let r=l;r<5;r++){
  let x=((1<<(r+1))-1)^((1<<l)-1);
  if(x!==31&&!Q.includes(x^31))Q.push(x);
}
const V=[0,1,0,1,0], memo=new Map, start=[1,1,1,1,1];
if(Q.length!==10)throw Error('alphabet');
function step(R,j,y){return R.map((r,i)=>Math.max(-1,r-+(y!==(Q[j]>>i&1))));}
function terminal(R){let x=0;R.forEach((r,i)=>{if(r>=0)x|=1<<V[i]});return x!==3;}
function win(R,U,d){
  if(terminal(R))return true;
  if(!d)return false;
  let key=[R.join(),U,d].join('|');
  if(memo.has(key))return memo.get(key);
  for(let j=0;j<Q.length;j++)if(!(U>>j&1)){
    if(win(step(R,j,0),U|1<<j,d-1)&&win(step(R,j,1),U|1<<j,d-1)){
      memo.set(key,true);return true;
    }
  }
  memo.set(key,false);return false;
}
if(win(start,0,4)||!win(start,0,5))throw Error('adaptive budget');
function choose(A,k){return k?A.flatMap((a,i)=>choose(A.slice(i+1),k-1).map(B=>[a,...B])):[[]];}
function good(R,S){
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(R[i]>=0&&R[j]>=0&&V[i]!==V[j]){
    if(S.filter(t=>((Q[t]>>i)^(Q[t]>>j))&1).length<=R[i]+R[j])return false;
  }
  return true;
}
const all=Q.map((_,i)=>i);
for(let b=1;b<=4;b++){
  const heads=choose(all,b).filter(H=>{
    const pool=choose(all.filter(i=>!H.includes(i)),5-b);
    for(let y=0;y<1<<b;y++){
      const R=H.reduce((S,j,i)=>step(S,j,y>>i&1),start);
      if(!pool.some(S=>good(R,S)))return false;
    }
    return true;
  }).map(H=>H.map(i=>Q[i]));
  if(JSON.stringify(heads)!==(b===2?'[[6,12]]':'[]'))throw Error('two batches');
}
```
This finite result does not prove the repeated-query all-lie adaptive conjecture. It does show that the one-lie improvement to four in that model uses a repeated **report** somewhere, not simply the extra ability to pool two physical quantities.
