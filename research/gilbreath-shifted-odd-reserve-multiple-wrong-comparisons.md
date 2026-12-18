# Exact short-tape Gilbreath reserve with several wrong reports

The [one-error signed-run test](./fermat-gilbreath-exact-322-cut-one-lie-signed-run-and-cubic-comparison-graph.md) measures the worst loss from one suffix flip. With two errors, two suffix flips in the same lane instead flip a bounded interval, so adding the one-error losses of different lanes misses a possibility. With k errors there is an exact small-state computation.

Integrate the reported adjacent XORs within each lane into signs x_0,…,x_(s−1), taking either initial sign. If b_i records whether an odd number of erroneous comparisons precedes position i, the actual sign equals x_i(−1)^b_i up to a global sign for that lane. Thus b_0=0 and across all lanes the total number of transitions of b is at most k. For one lane, each j≤k, and δ∈{±1}, maximize Σ_i δ x_i(−1)^b_i subject to exactly j transitions. Track the transition count and the terminal b. On each step either keep b for free or switch it at cost one. Taking the maximum over δ recovers the absolute signed sum. Combine the lanes with a max-plus budget convolution, maximizing over total cost ≤k. If this maximum is S and the full tape has q cells, the exact guaranteed odd reserve is (q−S)/2. Every retained optimization state represents actual choices of erroneous reports and gauge signs, so the lower envelope is attained, not merely a bound. No higher integer driver data is inferred from this parity certificate.

The method costs O(qk+Lk²) operations for L lanes. At k=1 it specializes to the prefix-extrema result. At k=2 on one lane it tests a single suffix or one interval. As a tiny example the two lanes ++--++-- and +-+- guarantee 6,4,3,2 odd cells at error budgets 0,1,2,3. They expose the difference between one surviving odd cell and a certified reserve. This can feed the integer budget check, but cannot replace its integer heights. The exhaustive small replay compares each result to all subsets of actual reports to flip.

```js
function reserve(lanes,k){
 const neg=-Infinity;
 let all=[0,...Array(k).fill(neg)];
 for(const x of lanes){
  if(!x.length)continue;
  const best=new Array(k+1).fill(neg);
  for(const sign of [1,-1]){
   let D=Array.from({length:k+1},()=>[neg,neg]);D[0][0]=sign*x[0];
   for(const xi of x.slice(1)){
    const E=Array.from({length:k+1},()=>[neg,neg]);
    for(let j=0;j<=k;j++)for(let b=0;b<=1;b++)
      E[j][b]=Math.max(D[j][b],j?D[j-1][1-b]:neg)+sign*(b?-xi:xi);
    D=E;
   }
   for(let j=0;j<=k;j++)best[j]=Math.max(best[j],...D[j]);
  }
  all=all.map((_,j)=>Math.max(...Array.from({length:j+1},(_,e)=>all[j-e]+best[e])));
 }
 return (lanes.reduce((s,x)=>s+x.length,0)-Math.max(...all))/2;
}
function check(){
 for(let n=1;n<=8;n++)for(let w=0;w<(1<<n);w++)for(let t=1;t<=3;t++){
  const L=Array.from({length:t},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>j%t===i).map(j=>w>>j&1?1:-1));
  const E=L.flatMap((x,i)=>x.slice(1).map((_,j)=>[i,j+1]));
  for(let k=0;k<=3;k++){
   let b=n;for(let m=0;m<(1<<E.length);m++)if(m.toString(2).replaceAll('0','').length<=k){
    const Z=L.map(x=>x.slice());for(let j=0;j<E.length;j++)if(m>>j&1){const [i,h]=E[j];for(let p=h;p<Z[i].length;p++)Z[i][p]*=-1;}
    b=Math.min(b,Z.reduce((a,x)=>a+(x.length-Math.abs(x.reduce((s,v)=>s+v,0)))/2,0));
   }
   if(reserve(L,k)!==b)throw Error([n,w,t,k]);}
 }
}
check();
```
