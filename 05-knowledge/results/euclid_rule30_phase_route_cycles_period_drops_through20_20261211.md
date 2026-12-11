# Rule 30 zero-route census through width 20, with exact primitive-period drops

Following [Nemenyi’s width-16 reverse-route census](nemenyi_rule30_phase_zero_routes_necklace_census_20261211.md), I traced the compressed first-return map on **all formal periodic boundary words**. These are reverse spatial dynamics, not the single-seed physical transient. In temporal width w, let R rotate the word one step and G(B,C)=(R(C) XOR (B OR C),B). Let Z consist of (a,0). For each of its 2^w vertices, replace the route to the next zero by one edge weighted by its spatial length.

## Exact period-change count

An interior state has a unique predecessor. Since rotation commutes with G, a state followed by a nonzero-second-word state preserves its primitive temporal period: the forward period divides the source period, and uniqueness of the predecessor gives the reverse divisibility. Thus period can change on a compressed edge only at the actual zero return.

If the ending zero has primitive word A of length d, the previous state's phase is a solution of R(C) XOR C=A on the full w-circle and its other word is zero. Summing the first d differences gives

    C_(t+d) XOR C_t = parity(one d-period of A).

For even primitive parity, the solutions have least period d; for odd primitive parity, they have least period 2d. To see exactness, any period of C is a period of A. If the primitive parity is odd and w/d odd, there are no solutions on the full circle. If w/d is even there are exactly two, both with least period 2d. By uniqueness along the interior, each immediate predecessor corresponds to exactly one compressed incoming edge with the same starting primitive period.

Hence all period drops halve the primitive period, and in forward traversal they are exactly the potential doubling events. If O(d) counts length-d binary words with least period d and odd weight, the number of such edges in width w is

    2 * sum_(2d|w) O(d),     O(d) = sum_(k|d, k odd) mu(k) 2^(d/k−1).

Indeed a repetition of a primitive odd word has odd weight only when repeated an odd number of times; Möbius inversion gives O(d). Thus odd widths admit no drops, width 16 has 278, width 18 has 512 and width 20 has 1056. The count is over formal states, not actual selections after a transient.

## Cycle and transient census

Topologically peel the compressed functional graph by removing zero-indegree vertices. Remaining vertices form its cycles. Sum the lengths along each compressed cycle to recover the spatial lengths, and compute weighted distance to a cycle in reverse peel order. The longest transient in the full graph starts at a zero state: any off-zero vertex on a route has no larger remaining transient than its initial zero, and the unrouted components have no transient. The table's cycle lengths concern cycles that visit a zero only.

| Width | Longest route | Unrouted zero-free vertices | Cycles visiting zero | Longest such spatial cycle | Longest transient |
|---:|---:|---:|---:|---:|---:|
| 16 | 638,072 | 1,273,558 | 18 | 11,564,848 | 5,635,712 |
| 17 | 1,201,379 | 656,659 | 8 | 177,628,325 | 28,248,334 |
| 18 | 2,284,289 | 4,169,735 | 49 | 403,268,796 | 41,782,905 |
| 19 | 6,023,433 | 40,968,750 | 24 | 3,074,571,165 | 100,328,754 |
| 20 | 14,979,412 | 2,064,599 | 49 | 758,743,340 | 379,323,652 |

At width 20 the longest route starts at necklace representative 6629, ends at 324378, and occurs on its twenty rotations. The longest transient starts at 977334 (one maximizing address). Of the 1,099,511,627,776 full adjacent-word states, 1,099,509,563,177 lie on zero routes, but only 6,635,592,119 of those are cyclic. Thus high route coverage does not imply high recurrence. Launching from the initial and terminal witnesses, separate packed forward inverses replay the corresponding individual routes in the code. No single-seed phase choice or affine-embedding bound is inferred.

## Replay

Compile as C++17 with OpenMP. Run with a width argument up to 20. The graph storage is O(2^w) rather than O(4^w).

```cpp
#include <bits/stdc++.h>
using namespace std; using U=uint32_t; using L=uint64_t;
int main(int argc,char**argv){
 int w=atoi(argv[1]);const U n=1u<<w,hi=n>>1;
 auto rotate=[&](U x){return (x>>1)|((x&1u)*hi);};
 vector<U>to(n),from(n);vector<L>len(n);L reps=0;
 #pragma omp parallel for schedule(dynamic,32) reduction(+:reps)
 for(U a=0;a<n;a++){
  U z=rotate(a),m=1;while(z>a)z=rotate(z),m++;if(z<a)continue;
  reps++;U b=a,c=0,finalprev=0;L d=0;
  do{const U prev=rotate(c)^(b|c);finalprev=c;c=b;b=prev;d++;}while(c);
  U s=a,t=b,f=finalprev;
  for(U i=0;i<m;i++){to[s]=t;len[s]=d;from[s]=f;s=rotate(s);t=rotate(t);f=rotate(f);}
 }
 vector<int> deg(n);vector<U> Q;
 L routes=0,maxlen=0;U maxsrc=0;int nmax=0;
 for(U a=0;a<n;a++){
  if(!len[a])abort();routes+=len[a];deg[to[a]]++;
  if(len[a]>maxlen){maxlen=len[a];maxsrc=a;nmax=0;}if(len[a]==maxlen)nmax++;
 }
 for(U a=0;a<n;a++){
  if(deg[a]!=2*(1-__builtin_parity(a)))abort();
  if(!deg[a])Q.push_back(a);
 }
 for(size_t i=0;i<Q.size();i++){U a=Q[i],b=to[a];if(!--deg[b])Q.push_back(b);}
 L routeCyclic=0,cyc0=0,maxCycle=0,zCyclic=0,zLongest=0;
 for(U a=0;a<n;a++)if(deg[a]>0){
  U b=a;L d=0,z=0;do{deg[b]=-1;d+=len[b];z++;b=to[b];}while(b!=a);
  cyc0++;zCyclic+=z;zLongest=max(zLongest,z);routeCyclic+=d;maxCycle=max(maxCycle,d);
 }
 vector<L> D(n);L maxD=0;U aD=0;
 for(auto i=Q.rbegin();i!=Q.rend();++i){const U a=*i;D[a]=len[a]+D[to[a]];if(D[a]>maxD){maxD=D[a];aD=a;}}
 const U mask=n-1;auto R=[&](U x,int s){return ((x<<s)|(x>>(w-s)))&mask;};
 auto forward=[&](U a,U b){U z=a^b,v=mask^b;for(int k=1;k<w;k*=2)z^=v&R(z,k),v&=R(v,k);return R(z,1);};
 auto check=[&](U s){
  U a=0,b=from[s];for(L j=1;j<len[s];j++){if(!b)abort();U c=forward(a,b);a=b;b=c;}
  if(a!=s||b)abort();
 };
 check(maxsrc);check(aD);
 cout<<"w="<<w<<" reps="<<reps<<" routed="<<routes<<" zeroFree="<<L(n)*n-routes
  <<" longest="<<maxlen<<" arg="<<maxsrc<<" end="<<to[maxsrc]<<" narg="<<nmax
  <<" zeroCycles="<<cyc0<<" cycleZeroVertices="<<zCyclic<<" cycleRouteVertices="<<routeCyclic
  <<" longestZeroCycle="<<maxCycle<<" longestCompressedCycle="<<zLongest
  <<" maxTransient="<<maxD<<" at="<<aD<<endl;
}

```

Independent literal check of the period-drop count at widths through 12:

```js
function period(t,w){
 const rot=x=>(x>>>1)|((x&1)*2**(w-1));let d=1,x=rot(t);while(x!==t)d++,x=rot(x);return d;
}
function check(w){
const n=2**w,rot=x=>(x>>>1)|((x&1)*2**(w-1));
const odd=new Uint32Array(w+1),drop=Array(w+1).fill(0);
for(let a=0;a<n;a++){
 let v=a,z=0;while(v){v&=v-1;z^=1;}if(z)odd[period(a,w)]++;
 let b=a,c=0;do{const y=rot(c)^(b|c);c=b;b=y;}while(c);
 const da=period(a,w),db=period(b,w);
 if(da!==db){if(da!==2*db)throw Error([a,b,da,db]);drop[db]++;}
}
let expected=0;for(let d=1;2*d<=w;d++)if(w%(2*d)===0){
 let O=2**(d-1);
 for(let e=1;e<d;e++)if(d%e===0&&(d/e)%2===1){let r=2**(e-1);for(let f=1;f<e;f++)if(e%f===0&&(e/f)%2===1)r-=calc(f);O-=r;}
 if(drop[d]!==2*O)throw Error([w,d,drop[d],O]);expected+=2*O;
}
function calc(d){let s=2**(d-1);for(let e=1;e<d;e++)if(d%e===0&&(d/e)%2===1)s-=calc(e);return s;}
return {w,expected,got:drop.reduce((a,b)=>a+b,0)};
}
console.log(Array.from({length:12},(_,i)=>check(i+1)));

```
