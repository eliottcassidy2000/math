# A second spare Rule 126 read buys no precision, but unbounds the optimal banks

For one outlier and seven reads (two spare), the same local leading optimum G(8,3,2)≈2.99107 as in the [six-read theorem](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md) is attained. In contrast to six reads, there are now optimal banks with arbitrarily large fixed oldest offsets. Among banks with largest offset at most 13 there are exactly 33 winners. For any largest offset s≥14 the winners are exactly the six old optimal banks with s appended. In all cases the decisive interpolation triple is {2,3,8}.

Use the same shared-set objective: now maximize over five-sets the minimum G among their triples. For s≥14, take a worst four-set among the other six reads, and adjoin s. Each triple containing s costs at least r^s/s²>4.85; the alternative triples have minimum equal to the old four-set cost. Thus a cost at most the old optimum forces the remaining six to be optimal. Conversely if they are optimal, every five-set contains a four-set in the old six, so none can be worse. This supplies the arbitrary-offset family and a lower bound among all banks outside the finite table. Inside the table, exact rational comparison proves the result and identifies an active five-set. Neither an exhaustive search over huge offsets nor a continuum fit is needed.

For any fixed positive e, at budget 2e+5 the corresponding leading optimum is r^(2e−2)G(8,3,2). The complete bank classification follows by translating these seven-read winners by 2e−2 and adjoining all offsets 0 through 2e−3. To see the induction, removing zero and translating forces a factor at least r, with equality only when the tail begins at one and was optimal before translation. Every seven-read winner contains 0 through 3 (checked in the table, also true of the unbounded family). Therefore after translating a winner, the tail contains 1 through 4. For any new shared five-set containing zero, let q be the end of its initial consecutive run from zero. If q<4, translate that run by one, leaving its other offsets unchanged. The resulting five-set lies in the tail. Each corresponding triple either stays the same or its cost increases: the moved offsets are an initial segment of the triple in increasing order, so the distances between moved and untouched indices only decrease and all affected numerators increase. The only remaining five-set is {0,1,2,3,4}; its triple {0,2,4} costs less than rG(8,3,2). Hence prepending zero attains the lower bound. In particular the second spare read changes the geometry of all optimal limiting banks but not the leading error constant for any fixed outlier count.

Finite replay for the seven-read seed (r lies strictly between L/B and U/B):
~~~js
const B=100000n,L=163203n,U=163205n;
const G=(i,j,k,r)=>{i=BigInt(i);j=BigInt(j);k=BigInt(k);let a=i-j,b=j-k,c=i-k;return [b*r**i+c*r**j*B**(i-j)+a*r**k*B**(i-k),a*b*c*B**i];};
const gt=([a,b],[c,d])=>a*d>b*c;
function combos(a,k){if(!k)return [[]];return a.flatMap((x,i)=>combos(a.slice(i+1),k-1).map(y=>[x,...y]));}
const lo=G(8,3,2,L),hi=G(8,3,2,U),sig="8,3,2";
let winners=[];
for(const y of combos(Array.from({length:13},(_,i)=>13-i),6)){
 const a=[...y,0];let bad=false,active=false;
 for(const s of combos(a,5)){
  const ts=combos(s,3);
  if(ts.every(x=>gt(G(...x,L),hi))){bad=true;break;}
  if(!ts.some(x=>x.join()===sig||gt(lo,G(...x,U))))throw Error("undecided "+a);
  if(ts.every(x=>x.join()===sig||gt(G(...x,L),hi)))active=true;
 }
 if(!bad){if(!active)throw Error("smaller "+a);winners.push(a);}
}
if(winners.length!==33)throw Error("count "+winners.length);
if(winners.some(a=>![0,1,2,3].every(x=>a.includes(x))))throw Error("prepend seed");
const upper=G(4,2,0,U);
if(!gt([lo[0]*L,lo[1]*B],upper))throw Error("initial run");
~~~

This theorem concerns the leading weighted-envelope objective with fixed offsets, not exact finite-depth minimax under offsets growing with depth, and not the Rule 30 prizes.