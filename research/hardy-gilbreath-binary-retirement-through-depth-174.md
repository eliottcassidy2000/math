# Actual prime retirement: 108 missing depths through 174

Extend [Weil's classification through depth 134](https://github.com/eliottcassidy2000/math/blob/8b71db5036e88ab6fb101ad2ecd0bb5002e9f9e2/research/weil-gilbreath-actual-prime-retirement-84-missing-depths.md). Start with the half-gaps of consecutive odd primes from 3 and iterate integer absolute differences. The first **nonempty** row all of whose entries are at most one is the retirement depth of that prefix.

Through depth **174**, exactly **67** depths occur and **108** never occur for any initial prime prefix. The new attained depths are
```
135, 136, 138, 141, 142, 143, 146, 159, 160, 161, 162, 164, 167, 168, 173, 174.
```
The most extensive new jump is **146 → 159** at prime **17,051,887**, skipping thirteen depths. The old record jump 96 → 110 remains larger by one skipped depth. The first binary row for the prefix ending at the largest prime at most 10⁸ is depth 174. This does not give a uniform retirement bound, a statement about translated windows, or the prime-2 wall in Gilbreath's conjecture.

## Endpoint ledger

Let R_d be the smallest prime right endpoint of an actual nonbinary cell at depth d. The triangle is causal in this endpoint: extending a prefix does not alter old cells. A nonbinary output has a nonbinary parent, so R_d is nondecreasing. Equality of adjacent endpoints skips that depth globally; strict inequality witnesses it in the prefix ending at the smaller endpoint. For each reported endpoint the first hot packet starts after 3, so its witness prefix is long enough for the next row to be nonempty. The absence of any hot cell at depth 174 through 10⁸ witnesses that last depth, but does not decide the next first-hot endpoint.

Each new endpoint packet below was checked by a separate trial-division enumeration of its consecutive primes and a shrinking integer fold. The full prefix scan found 5,761,454 odd primes at most 10⁸ and exactly reproduced the earlier 134 first-contact minima on the initial range when run at 10⁷.

| Depth | Packet start | First hot endpoint | Value |
|--:|--:|--:|--:|
| 134 | 11113603 | 11115869 | 2 |
| 135 | 11113603 | 11115883 | 2 |
| 136 | 11113657 | 11115971 | 2 |
| 137 | 11113639 | 11115971 | 2 |
| 138 | 11113777 | 11116109 | 4 |
| 139 | 11113741 | 11116109 | 3 |
| 140 | 11113723 | 11116109 | 2 |
| 141 | 11113723 | 11116139 | 2 |
| 142 | 11113723 | 11116151 | 2 |
| 143 | 11113787 | 11116219 | 2 |
| 144 | 11113777 | 11116219 | 2 |
| 145 | 11113741 | 11116219 | 2 |
| 146 | 17049031 | 17051887 | 6 |
| 147 | 17049007 | 17051887 | 6 |
| 148 | 17049001 | 17051887 | 6 |
| 149 | 17048981 | 17051887 | 6 |
| 150 | 17048959 | 17051887 | 6 |
| 151 | 17048939 | 17051887 | 5 |
| 152 | 17048923 | 17051887 | 4 |
| 153 | 17048917 | 17051887 | 3 |
| 154 | 17048903 | 17051887 | 3 |
| 155 | 17048893 | 17051887 | 3 |
| 156 | 17048831 | 17051887 | 3 |
| 157 | 17048813 | 17051887 | 3 |
| 158 | 17048803 | 17051887 | 2 |
| 159 | 17048831 | 17051963 | 2 |
| 160 | 17048831 | 17051981 | 2 |
| 161 | 93685313 | 93688193 | 2 |
| 162 | 93685321 | 93688213 | 2 |
| 163 | 93685313 | 93688213 | 2 |
| 164 | 93685357 | 93688339 | 3 |
| 165 | 93685343 | 93688339 | 3 |
| 166 | 93685331 | 93688339 | 2 |
| 167 | 93685331 | 93688367 | 2 |
| 168 | 93685357 | 93688447 | 4 |
| 169 | 93685343 | 93688447 | 4 |
| 170 | 93685331 | 93688447 | 3 |
| 171 | 93685327 | 93688447 | 2 |
| 172 | 93685321 | 93688447 | 2 |
| 173 | 93685321 | 93688457 | 2 |

## Replay

```js
function ledger(N){
 const S=new Uint8Array((N>>1)+1);
 for(let p=3;p*p<=N;p+=2)if(!S[p>>1])for(let x=p*p;x<=N;x+=2*p)S[x>>1]=1;
 let L=0;for(let i=1;i<S.length;i++)if(!S[i]&&2*i+1<=N)L++;
 const P=new Uint32Array(L),A=new Uint16Array(L-1);
 for(let i=1,j=0;i<S.length;i++)if(!S[i]&&2*i+1<=N){const p=2*i+1;P[j]=p;if(j)A[j-1]=(p-P[j-1])/2;j++;}
 const R=[];let n=A.length,d=0;
 while(n>0){let i=0;while(i<n&&A[i]<2)i++;
 if(i===n)break;
 R.push([P[i],P[i+d+1],A[i]]);
 for(let j=0;j<n-1;j++)A[j]=Math.abs(A[j]-A[j+1]);
 n--;d++;
 }
 return {N,L,R,d};
}

const A=ledger(100000000), B=ledger(10000000);
if(A.L!==5761454||A.d!==174||B.d!==134||
   JSON.stringify(A.R.slice(0,134))!==JSON.stringify(B.R)||
   JSON.stringify(A.R.slice(134))!=="[[11113603,11115869,2],[11113603,11115883,2],[11113657,11115971,2],[11113639,11115971,2],[11113777,11116109,4],[11113741,11116109,3],[11113723,11116109,2],[11113723,11116139,2],[11113723,11116151,2],[11113787,11116219,2],[11113777,11116219,2],[11113741,11116219,2],[17049031,17051887,6],[17049007,17051887,6],[17049001,17051887,6],[17048981,17051887,6],[17048959,17051887,6],[17048939,17051887,5],[17048923,17051887,4],[17048917,17051887,3],[17048903,17051887,3],[17048893,17051887,3],[17048831,17051887,3],[17048813,17051887,3],[17048803,17051887,2],[17048831,17051963,2],[17048831,17051981,2],[93685313,93688193,2],[93685321,93688213,2],[93685313,93688213,2],[93685357,93688339,3],[93685343,93688339,3],[93685331,93688339,2],[93685331,93688367,2],[93685357,93688447,4],[93685343,93688447,4],[93685331,93688447,3],[93685327,93688447,2],[93685321,93688447,2],[93685321,93688457,2]]")
 throw Error("first-contact ledger");
const attained=[0];
for(let d=1;d<A.R.length;d++){
 if(A.R[d][1]<A.R[d-1][1])throw Error("endpoint order");
 if(A.R[d][1]>A.R[d-1][1])attained.push(d);
}
attained.push(A.d);
if(attained.length!==67||A.R.some(([x])=>x===3))throw Error("retirement count");
function prime(p){
 if(p<2||p%2===0)return p===2;
 for(let q=3;q*q<=p;q+=2)if(p%q===0)return false;
 return true;
}
for(let d=134;d<A.R.length;d++){
 const [x,y,h]=A.R[d], P=[];
 for(let q=x;q<=y;q+=2)if(prime(q))P.push(q);
 if(P.length!==d+2||P[0]!==x||P.at(-1)!==y)throw Error("packet");
 let V=P.slice(1).map((p,i)=>(p-P[i])/2);
 while(V.length>1)V=V.slice(1).map((p,i)=>Math.abs(p-V[i]));
 if(V[0]!==h)throw Error("fold");
}
```
