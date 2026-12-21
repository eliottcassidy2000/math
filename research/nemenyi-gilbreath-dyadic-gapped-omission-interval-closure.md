# No two-hit gap strips: exact dyadic gapped ranks by interval arithmetic

Specialize the [gapped Pascal-strip rank theorem](https://github.com/eliottcassidy2000/math/blob/833bd27b8ebbf9345e43ee41840f741d464d1642/research/heraclitus-gilbreath-gapped-omission-pascal-strip-ranks.md) to S=N−m a power of two, S>=2, with fixed endpoints 0,N and q>=m allowed interior sites. The rank of all order-m coefficient vectors uses only interval lengths and **two threshold crossings for one base**. No chain enumeration or Gaussian elimination is needed. This concerns parity only.

## The geometric constraint removes the long-strip case

Write the allowed sites as a_0<...<a_(q−1). Between two successive allowed sites, the distance is at most N−q: the gap uses distance one plus at most N−1−q missing interior sites. Thus every strip [a_j,a_(j+1)−1] has length at most N−q<=N−m=S.

For strip j, put rmin=max(0,m−1−j) and rmax=min(m−1,q−j−2). The feasible right counts r fill that entire interval. Lucas's rule for the dyadic S says each row of that strip can hit only r and r+S. Those two edge indices are S apart, so **both cannot be inside a valid strip**. All nonzero rows are therefore singletons, even for arbitrarily gapped allowed sites. Its exact contribution is the cardinality of the intersection of the strip with
```
[rmin,rmax] union [rmin+S,rmax+S].
```
Take the union E of these enabled edge intervals over the disjoint strips. The exchange space is the path boundary of all coordinate vectors supported on E.

## The base is an interval, not a dense Pascal vector

For one fixed allowed m-set M, define the increasing integer step function f(i)=i−#{x in M:x>i}. At a marked point it jumps by 2, and at any other point it jumps by 1. Define i_0 and i_S as the first indices at which f reaches or exceeds 0 and S. Both exist because f(0)=−m and f(N)=N.

At an unmarked point the transposed Pascal rule selects exactly f(i)=0 or f(i)=S. At a marked point its total becomes S+1, selecting exactly f(i) in {0,1,S,S+1}. For each threshold t in {0,S}, the crossing vertex either hits f=t, or jumps to t+1 at a marked point. It is the only vertex selected near that threshold: if the next value is t+1 after an exact hit, its step was 1 and that point is unmarked. The two crossings are distinct since S>=2. Thus c(M) has exactly the two coordinate ones i_0,i_S. Its unique primitive on path edges is the interval [i_0,i_S−1].

The rank is **|E| + 1[[i_0,i_S−1] is not contained in E]**. This applies with any base M, for example the leftmost m allowed sites. Count the intervals without visiting each edge; find the crossings by searching the sorted marks. The edge geometry remains correct at length exactly S because the rightmost edge index of a strip of length S is only S−1 above its left endpoint. The single-span S=1 is excluded from the formula; there m=N−1 and there is only one allowed omission set.

The replay checks 2,334 dyadic cases (all permitted-site patterns through N=11), against literal coefficient rank, and verifies the two-point form of the base in each case.

```js
function pow2(x){return x>0&&!(x&(x-1));}
const cap=(a,b,c,d)=>Math.max(0,Math.min(b,d)-Math.max(a,c)+1);
function closed(N,A,m){
 const S=N-m,M=A.slice(0,m),I=[];
 for(let j=0;j+1<A.length;j++){
  const a=A[j],b=A[j+1]-1,lo=Math.max(0,m-1-j),hi=Math.min(m-1,A.length-j-2);
  if(b-a+1>S)throw Error("illegal gap");
  const B=[[Math.max(a,lo),Math.min(b,hi)],[Math.max(a,lo+S),Math.min(b,hi+S)]].filter(([x,y])=>x<=y);
  if(B.length===2&&B[1][0]<=B[0][1]+1)I.push([B[0][0],Math.max(B[0][1],B[1][1])]);
  else I.push(...B);
 }
 function cross(t){let lo=0,hi=N;
  while(lo<hi){const x=(lo+hi)>>1,f=x-M.filter(y=>y>x).length;if(f>=t)hi=x;else lo=x+1;}
  return lo;
 }
 const a=cross(0),b=cross(S);
 return [I.reduce((s,[x,y])=>s+y-x+1,0)+
   +(I.reduce((s,[x,y])=>s+cap(x,y,a,b-1),0)<b-a),a,b];
}
function coeff(N,M){let v=0n;for(let i=0;i<=N;i++){
 const u=i-M.filter(q=>q>i).length,w=N-i-M.filter(q=>q<i).length;
 if(u>=0&&w>=0&&!(u&w))v|=1n<<BigInt(i);
 }return v;
}
function rank(A){const b=[];
 for(let v of A)while(v){let i=v.toString(2).length;if(b[i])v^=b[i];else{b[i]=v;break;}}
 return b.filter(Boolean).length;
}
let n=0;
for(let N=3;N<=11;N++)for(let mask=0;mask<1<<(N-1);mask++){
 const A=Array.from({length:N-1},(_,i)=>i+1).filter((_,i)=>mask>>i&1);
 for(let m=1;m<=A.length;m++)if(N-m>=2&&pow2(N-m)){
  const [r,a,b]=closed(N,A,m),X=[];
  for(let j=0;j<1<<A.length;j++){
   const M=A.filter((_,i)=>j>>i&1);if(M.length===m)X.push(coeff(N,M));
  }
  if(rank(X)!==r || X[0]!==((1n<<BigInt(a))|(1n<<BigInt(b))))throw Error("rank or crossing");
  n++;
 }
}
if(n!==2334)throw Error("census");
```
