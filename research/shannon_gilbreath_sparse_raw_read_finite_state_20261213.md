# Exact sparse Gilbreath wall read schedules are finite-state

Use the [marked all-width inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md) in a parity-zero cap-two block. After aligning the delay, L=(1+z)^r maps the binary wall word y to the contact word Ly modulo z^n. A fixed marked set of raw slots detects every nonzero input of weight at most k iff there is no nonzero y that vanishes on the read slots and has |Ly|<=k. The all-zero transcript gives the same lower bound for adaptive detection. Fixed localization is exactly the same optimization with 2k replacing k, since every weight-at-most-2k discrepancy is a difference of two k-sparse contact tapes.

## Finite state and exact eventual rational slope

Scan the read/skip word. The state has one truncated cost for each r-bit history of y. It is the minimum contact weight so far among nonzero hidden prefixes with that history (infinity if strictly above k or impossible). At a read, the next y is forced zero; at a skip either bit is legal. Update the next history and add the XOR of the next y bit with the old bits whose lags are nonzero submasks of r. Always allow the identically zero prefix as a separate dormant state, so a new 1 can enter at any skip. If the cost for a *previously nonzero* prefix of history zero is <=k, discard the state forever, since the offending tape can now coast with zeros. At the actual endpoint, accept only states with no finite cost in any history: inputs and outputs are truncated at this boundary, not silently flushed.

Give edges weight 1 for a read and 0 for a skip. Then the shortest length-n walk from the empty state to an accepting state is the exact budget. The finite graph further proves the exact eventual form: there exist p,q and n0 such that B(n+q)=B(n)+p for all n>=n0. Trim the graph to paths between start and acceptance. Let lambda be its least cycle mean. A reachable cycle with that mean can be repeated then connected to acceptance; appending at most one cycle length of read-only edges fills all remaining lengths, since acceptance persists under reads. Every walk of length n costs at least lambda*n-O(1) by cycle deletion. Subtract the rational mean and scale to integers. With no negative cycles, a shortest-distance potential makes the reduced edge weights nonnegative for all vertices. For optimal accepting walks the reduced total is bounded, hence every prefix uses only a bounded reduced-cost budget. A second finite-state machine storing that cost computes the exact optimum correction, which is eventually periodic by iterating its reachable sets. Thus rational limiting density and a bounded, eventually periodic correction do not require a special binary shape of r.

## Exact finite examples

At each row of the table, for every n>=start write n=start+q*period+j. The exact budget is q*increment plus the j-th entry of the block. Explicit machine certificates come from repetition of the whole normalized shortest-cost vector, not extrapolation from scalar counts.

| Width r | Contact cap k | States | Start | Period | Increment | Block |
|---|---|---|---|---|---|---|
|5|2|57|8|4|1|5,5,5,5|
|5|3|67|8|4|1|5,6,6,6|
|7|4|377|10|3|2|8,9,9|
|7|5|397|10|3|2|8,9,10|
|7|6|399|10|4|3|9,9,10,11|
|7|7|400|10|4|3|9,10,10,11|
|9|2|1013|16|8|1|9,9,9,9,9,9,9,9|
|9|3|1599|16|8|1|9,10,10,10,10,10,10,10|

This lifts the [two/three-contact density](https://github.com/eliottcassidy2000/math/commit/d813088267dd7011ade25dd1084348092227c4ed) and [Mersenne-width density](https://github.com/eliottcassidy2000/math/commit/cda7252d46a13be7d439b4fecae47aa6da42eb02) formulas to exact terminal prices in these examples. Nothing here asserts that prime contacts are sparse.

### Replay (JavaScript; small-width instances)

```js
function solve(r,k,limit=20000){
 const N=1<<r, cap=k+1,M=N-1;let mask=0;for(let d=1;d<=r;d++)if((d&r)===d)mask|=1<<(d-1);
 let par=Array.from({length:N},(_,i)=>i.toString(2).split("1").length%2^1);
 let init=Array(N).fill(cap);const key=a=>String.fromCharCode(...a);
 let st=[init], dict=new Map([[key(init),0]]), trans=[],ok=[];
 function step(a,read){let v=Array(N).fill(cap);if(!read)v[1]=1;
 for(let h=0;h<N;h++)if(a[h]<cap){let c=a[h]+par[h&mask],d=(h<<1)&M;if(c<v[d])v[d]=c;if(!read){c=a[h]+(1^par[h&mask]);if(c<v[d|1])v[d|1]=c;}}
 return v[0]<=k?null:v;}
 for(let i=0;i<st.length;i++){if(st.length>limit)return {limit:st.length};let a=st[i];ok[i]=a.every(x=>x===cap);trans[i]=[0,1].map(read=>{let v=step(a,read);if(!v)return -1;let s=key(v),j=dict.get(s);if(j===undefined){j=st.length;dict.set(s,j);st.push(v);}return j;});}
 return {states:st.length,st,trans,ok};}
function certificate(r,k){
 const {states:K,st,trans,ok}=solve(r,k);
 let d=st.map((_,i)=>i===0?0:Infinity), seen=new Map(), values=[];
 for(let n=0;;n++){
 let p=Math.min(...d),key=d.map(x=>x-p).join(",");
 if(seen.has(key)){let [a,base]=seen.get(key);return {r,k,K,a,period:n-a,increment:p-base,prefix:values.slice(0,a),block:values.slice(a)};}
 seen.set(key,[n,p]);values.push(Math.min(...d.filter((_,i)=>ok[i])));
 let nd=d.map(()=>Infinity);
 for(let s=0;s<K;s++)if(Number.isFinite(d[s]))for(let w=0;w<=1;w++){
 let v=trans[s][w];if(v>=0)nd[v]=Math.min(nd[v],d[s]+w);
 }d=nd;
 }
}
for(const [r,k] of [[5,2],[5,3],[7,4],[7,5],[7,6],[7,7],[9,2],[9,3]])console.log(certificate(r,k));
```
