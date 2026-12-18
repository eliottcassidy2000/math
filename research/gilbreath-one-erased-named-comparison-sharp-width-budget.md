# A sharp 105-read Gilbreath parity certificate with one erased named comparison

The [component-minority formula](https://github.com/eliottcassidy2000/abstract-structures/blob/5f79a26e7fb1d6f0bff1e883a93bf8d846df058c/abstract-concepts/gilbreath-tail-reserve-short-xor-certificates.md) permits comparisons anywhere within a dyadic lane. Its sharp clean certificate uses one unequal pair per required odd cell. The [tight two-deletion construction](https://github.com/eliottcassidy2000/math/blob/0dfa62ce87da4a6f881a1b96a32c09ce1371b6de/research/erdos-gilbreath-tight-reserve-any-minority-two-errors.md) instead spends extra edges on connected components. The one-erasure case has an exact crossover between these regimes.

## Exact named-bank theorem

Let B be the sum of per-lane minority counts on a known tape, and let k≥1 be the requested lower bound. The bank is chosen for this tape, may use either XOR value, cannot repeat a physical comparison, and must certify B≥k even after any one named comparison is erased. For each possible received transcript, every compatible tape must meet the threshold.

- If B<k no certificate exists.
- If B≥k+1 the minimum is k+1 distinct comparisons.
- If B=k the minimum is 2k, except that a lane consisting of one zero and one one makes certification impossible.

For the slack case, take k+1 disjoint opposite-bit pairs within lanes. After an erasure at least k remain. Conversely, every clean record of at most k−1 comparisons is compatible with reserve at most k−1: its component minority total is at most its edge count.

For the tight case, choose each lane's true minority sign (either sign in a tie). The undeleted bank and each deletion must give components with at least as many true majority as minority vertices. Necessity: if one component is minority-heavy, flipping it alone produces a tape with strictly fewer than k true-minority-sign cells, hence smaller reserve. Sufficiency: each component guarantees exactly its true minority count; these sum to k. A connected component containing b positive minority vertices needs v≥2b vertices. If v>2b it needs at least 2b edges by connectivity. If v=2b and it has fewer than 2b edges it is a tree; remove a leaf edge. A minority leaf is then isolated, whereas a majority leaf leaves the remaining component minority-heavy. Thus every component costs at least 2b. For a lane with r minority vertices, use an alternating cycle on r+r vertices if r≥2; deleting one edge still leaves it connected and balanced. If there is a spare majority, equally use an alternating path on r+(r+1) vertices; deleting any edge leaves a balanced path and a majority-heavy path. A tied two-vertex lane has only one available read and cannot be protected. This is a statement about a certificate chosen after the tape is known, not blind discovery.

More generally, with t unflagged wrong reports and e flagged erasures, the exact budget is k+2t+e whenever B≥k+2t+e and the bank must accept every such corruption of its own true record. Take that many disjoint unequal pairs and subtract t from the number of unerased ones. For the lower bound, if the bank has fewer comparisons, keep up to k−1 truthful coordinates and construct a below-threshold tape matching them using component complements. Its comparison codeword and the true one's differ at no more than 2t+e coordinates. Erasing up to e such coordinates leaves two words within distance 2t, so the same remaining report can be explained with at most t lies on either side. This lower bound does not assume slack.

## Exact finite width crossover on primes through 30 million

Take the same 16 erased phases, parity register and running half-gap budget (minus one) as in the [adjacent-report scan](https://github.com/eliottcassidy2000/math/blob/9389e7ca5f0ceff0812cfb58aaade02cae5fb9d3/research/gilbreath-two-wrong-adjacent-reports-sharp-342-cut.md). As there, only endpoints with enough rows for the chosen width are included.

| Width | Minimum clean surplus B−k | Worst named-bank cost under one erasure |
|---:|---:|---:|
| 321 | −1 | impossible at 26,312,717 |
| 322 | 0 | 208 |
| 323 | 0 | 208 |
| 324 | 1 | 105 |
| 325 | 2 | 105 |
| 326 | 3 | 105 |

The only tight endpoint at either 322 or 323 is 26,312,717, with k=104, so width 324 is sharp for the worst-case 105-report certificate (the same witness is eligible at all smaller widths). This is a width-versus-transmission tradeoff, not a replacement for the one-lie adjacent-observation experiment. On the same finite range, width 325 and 106 named reads suffice for one wrong report *or* two erasures; width 326 and 107 named reads suffice for one wrong report *and* one erasure. The read counts are minimal in their respective fault models once the width is sufficient. These widths are the first to provide the indicated clean surplus, not asserted to be the smallest at which some more elaborate certificate handles the same mixed faults.

All reads concern a parity reserve, not an integer suffix, a gap bound or the leading wall of Gilbreath's conjecture.

## Exact replay (C++17)

Columns are width, number below threshold, first such prime, number exactly tight, first such prime, largest tight threshold, maximum successful one-erasure budget, and minimum clean surplus. In this scan every lane has well over two slots.

```cpp
#include<bits/stdc++.h>
using namespace std;
int main(){
 constexpr int X=30000000,Q=370;
 vector<unsigned char> bad(X+1),w; vector<int> p;
 for(int j=3;j<=X;j+=2) if(!bad[j]){
  p.push_back(j); w.push_back((j>>1)&1);
  if(1LL*j*j<=X)for(int n=j*j;n<=X;n+=2*j)bad[n]=1;
 }
 for(int b=1;b<(int)w.size();b*=2)for(int j=0;j<(int)w.size();j++)if(j&b)w[j]^=w[j^b];
 int y[Q]={}, cap=0; array<array<int,7>,Q+1> a{}; for(auto& v:a)v[6]=100;
 for(int m=0;m<(int)p.size();m++){
  if(m)cap=max(cap,(p[m]-p[m-1])/2);
  const int k=max(cap,m+1<(int)p.size()?(p[m+1]-p[m])/2:0)-1;
  int x=w[m], B=0, s[16]={};
  for(int j=0;j<Q;j++){
   swap(x,y[j]);x^=y[j];
   const int c=j&15, t=s[c]+(y[j]?1:-1);
   B+=(1+abs(s[c])-abs(t))/2; s[c]=t;
   int q=j+1;
   if(q<317 || m<q)continue;
   auto& v=a[q];v[6]=min(v[6],B-k);
   if(B<k){++v[0];if(!v[1])v[1]=p[m];}
   else{
    if(B==k){++v[2];if(!v[3])v[3]=p[m];v[4]=max(v[4],k);}
    v[5]=max(v[5],B==k?2*k:k+1);
   }
  }
 }
 for(int q=317;q<=Q;q++){cout<<q;for(int v:a[q])cout<<' '<<v;cout<<'\n';}
}
```

An independent finite check exhausted every simple bank on up to six cells, with every split into at most two nonempty consecutive lanes, all binary labels and positive admissible thresholds: 938 tape/partition/threshold cases. Its oracle is comparison-code distance at least two from every below-threshold tape, rather than component counting.

```js
let cases=0;const pop=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
for(let n=2;n<=6;n++)for(let split=1;split<=n;split++){
 const lanes=[(1<<split)-1,((1<<n)-1)^((1<<split)-1)],edges=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((i<split)===(j<split))edges.push([i,j]);
 const size=1<<edges.length,word=Array.from({length:1<<n},(_,t)=>edges.reduce((p,[i,j],k)=>p|((((t>>i)^(t>>j))&1)<<k),0));
 const b=(t,L)=>Math.min(pop(t&L),pop((~t)&L));const B=word.map((_,t)=>b(t,lanes[0])+b(t,lanes[1]));
 for(let t=0;t<word.length;t++)for(let k=1;k<=B[t];k++){
  let best=99;
  const lower=word.map((_,u)=>u).filter(u=>B[u]<k).map(u=>word[t]^word[u]);
  for(let g=1;g<size;g++){const w=pop(g);if(w>=best)continue;if(lower.every(d=>pop(d&g)>=2))best=w;}
  const pred=B[t]>k?k+1:lanes.some(L=>pop(L)===2&&b(t,L)===1)?99:2*k;
  if(best!==pred)throw [n,split,t,k,best,pred];cases++;
 }
}if(cases!==938)throw cases;
```
