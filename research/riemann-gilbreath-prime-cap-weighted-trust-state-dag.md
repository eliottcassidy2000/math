# A bounded-history DAG optimizes robust prime-cap witness lists

This independently reproduces [Weil's joint two-deletion optimum](https://github.com/eliottcassidy2000/math/blob/50aa69615dbe6003be63637025451e4061f99476/research/weil-gilbreath-lexicographic-trusted-prime-cap-witnesses.md) by a different shortest path. Instead of taking the intervals between trusted primes as edges, use a sliding state of at most e+1 witnesses. It generalizes directly to unequal costs for optional and trusted checks at individual sites; interval greedy alone optimizes counts, not those arbitrary costs.

Order the allowed locations. Both endpoints are trusted. On each partial list, retain its last trusted witness and all later optional witnesses, discarding from the front until at most e+1 remain. To append a location y, check y−x≤D for the oldest retained x. If y is trusted the next state is just [y]; otherwise append it and truncate again. The predecessor x is precisely the farthest back one can force by deleting at most e selected optional witnesses while keeping y; no more distant predecessor is possible because of the intervening trust or the deletion budget. Thus testing all these appends is equivalent to the exact robustness requirement. Strictly increasing addresses make the state graph acyclic. Pay the cost of y on its edge, and minimize cost by dynamic programming. For the lexicographic objective, pay one unit per point and more than the total number of points for every extra trusted point. Site-dependent costs or Pareto bookkeeping do not change the state rule.

A minimal synthetic discrepancy is allowed sites (0,1,2,3,4,6), bound 3, and two optional losses. Greedy stabbing of the scarce windows trusts 4 and requires the full list: on the approach to 4 the three optional sites 1,2,3 all have to remain available. Trust 3 instead, and (0,3,6) certifies the same bound without any optional sites. Both use one extra trusted point, but the total list sizes including the left anchor are six versus three.

## Independent prime-panel check

Each row gives left and right anchors, half-gap cap, optimal (extra trusted,total listed excluding the left anchor), and the total listed after separately choosing the rightmost greedy trust points. This end accounting is the same as Hardy and Weil.
- 37957–80603, cap 36: 23 / 1995 versus 1999
- 80603–168781, cap 43: 22 / 3477 versus 3481
- 168781–359783, cap 43: 124 / 7522 versus 7545
- 359783–767029, cap 57: 49 / 11868 versus 11881
- 767029–1663457, cap 66: 33 / 22472 versus 22477
- 1663457–3598319, cap 74: 49 / 43420 versus 43438
- 3598319–7659347, cap 77: 106 / 87390 versus 87410
- 7659347–16290089, cap 77: 371 / 186890 versus 186972

Totals are 777 extra trusted primes and 365,034 listed, versus 365,203 with the separately greedy trust placement. These are primality witnesses for the finite cap only; this does not verify prime indexing or the independent height flags.

```js
function sieve(N){const a=new Uint8Array(N+1),p=[];for(let j=2;j<=N;j++)if(!a[j]){p.push(j);if(j*j<=N)for(let k=j*j;k<=N;k+=j)a[k]=1;}return p;}
function solve2(p,D,fixed){
 const N=p.length,W=N+1,M=D+2, S=new Array(N);
 let high=0;const R=new Int32Array(N);
 for(let j=0;j<N;j++){while(high+1<N&&p[high+1]<=p[j]+D)high++;R[j]=high}
 let locked=new Uint8Array(N);
 if(fixed){let old=-1;for(let j=0;j<N&&R[j]<N-1;j++)if(R[j]-j<=2&&old<=j){old=R[j];locked[old]=1;}}
 function add(j,key,value){let q=S[j];if(!q)S[j]=q=new Map();const old=q.get(key);if(old===undefined||value<old)q.set(key,value);}
 add(0,0,0);
 for(let j=0;j<N-1;j++){const q=S[j];if(!q)continue;
  for(const [key,value] of q){const a=j-(key/M|0), b=j-key%M;for(let k=j+1;k<=R[a];k++){
   if(k===N-1||!fixed||locked[k])add(k,0,value+(k===N-1?1:1+W));
   if(k<N-1&&(!fixed||!locked[k]))add(k,(k-b)*M+(k-j),value+1);
  }}S[j]=null;
 }
 const n=S[N-1]?.get(0)??Infinity;return [Math.floor(n/W),n%W];
}
const T=[[37957,80603,36],[80603,168781,43],[168781,359783,43],[359783,767029,57],[767029,1663457,66],[1663457,3598319,74],[3598319,7659347,77],[7659347,16290089,77]];
const P=sieve(16290089);
for(const [a,b,h] of T){const p=P.slice(P.indexOf(a),P.indexOf(b)+1);console.log(a,b,h,solve2(p,2*h,false),solve2(p,2*h,true));}
```
