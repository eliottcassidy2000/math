# Fifth-filter mass-seven exclusion on redesigned irrational phase

The previous [all-exponent signed partial occupancy test](https://github.com/eliottcassidy2000/math/commit/b092a63502eb4cfc276cd6ba1492c04e6d491ae4) now applies to beta=3875/4096+sqrt(2)/2^32 and ordered filters (0,10,11),(0,31,34),(0,3,9),(0,9,19) (each first two positive, last negative). These four binary-legal trinomials have absolute evaluation product below one at R=2187/2048. The new claim: on this fixed phase, **any fifth integer filter with P(1)=1 and |P(R)|<1 has coefficient mass at least 9**. The same exact descending algebraic-gap and sample occupancy rules prove this without an exponent cutoff. The 37-component fourth output is tested with all known exponent offsets through 512; cumulative absolute exponents <=585, hence rational midcell samples are exact under the small irrational perturbation. No surviving node reached the implementation fence. Mass1 cannot contract, mass3 has 300 normalized absolute-contracting shapes and none are legal on this phase. For masses5 and7 the exact signed-occupancy counts are:
```json
{
  "mass5": {
    "cap": 512,
    "visits": [
      2,
      98,
      2317,
      0,
      0
    ],
    "pruned": [
      0,
      0,
      0,
      41222,
      0
    ],
    "capHits": 0,
    "maxSpan": 0,
    "contracted": 0,
    "found": []
  },
  "mass7": {
    "cap": 512,
    "visits": [
      2,
      118,
      3596,
      91466,
      5784,
      2,
      0
    ],
    "pruned": [
      0,
      0,
      0,
      0,
      1972497,
      93996,
      1
    ],
    "capHits": 0,
    "maxSpan": 0,
    "contracted": 0,
    "found": []
  }
}
```

In particular at mass5 all 41,222 possible fourth partial nodes fail binary completion before testing a fifth signed term; mass7 leaves only two depth-six partials, one possible final algebraic candidate, rejected. The result does not exclude a different four-filter chain, more than seven mass, or physical Collatz.

```js
function search5(cap=512){
 const M=2187n,D=2048n,mp=[1n],dp=[1n];for(let j=1;j<=cap;j++){mp.push(mp[j-1]*M);dp.push(dp[j-1]*D)}
 const N=4096,mask=(1n<<4096n)-1n,rot=(x,k)=>{k=BigInt(((k*3875)%N+N)%N);return ((x<<k)|(x>>(4096n-k)))&mask};let x=(1n<<2048n)-1n;for(let [a,b,c] of [[0,10,11],[0,31,34],[0,3,9],[0,9,19]])x=rot(x,a)^rot(x,b)^rot(x,c);
 const rots=Array.from({length:cap+1},(_,j)=>rot(x,-j));let visits=Array(5).fill(0),pruned=Array(5).fill(0),branches=0,found=[],capHits=0,maxSpan=0,contracted=0;
 // partial occupancy exactly in categories -3..4, shifted by +3. All output bits correspond to rational midcell samples.
 function add(A,b,s,p,n){
   let C=Array(6).fill(0n),other=mask^b;
   for(let i=0;i<6;i++)if(A[i]){C[i]|=A[i]&other;if(i+s>=0&&i+s<6)C[i+s]|=A[i]&b;else if(A[i]&b)throw Error("category overflow")}
   for(let i=0;i<2-p;i++)if(C[i])return null;
   for(let i=4+n;i<6;i++)if(C[i])return null;
   return C
 }
 function loop(st,q,k,p,n,A){
   visits[st.length-1]++;let r=p+n;if(!r){if(q> -dp[k]&&q<dp[k]){contracted++;maxSpan=Math.max(maxSpan,k);found.push({terms:st.map(([j,s])=>[k-j,s]),num:String(q),den:String(dp[k])})}return}
   for(let j=k;j<=cap;j++){
      let partial=q*mp[j-k];if((partial<0n?-partial:partial)>=BigInt(r+1)*dp[j])break;
      if(j===cap)capHits++;
      let last=st[st.length-1][1],b=rots[j];
      if(p&&(j!==k||last===1)){let C=add(A,b,1,p-1,n);if(C)loop(st.concat([[j,1]]),partial+dp[j],j,p-1,n,C);else pruned[st.length]++}
      if(n&&(j!==k||last===-1)){let C=add(A,b,-1,p,n-1);if(C)loop(st.concat([[j,-1]]),partial-dp[j],j,p,n-1,C);else pruned[st.length]++}
   }
 }
 let A=Array(6).fill(0n);A[2]=mask;loop([[0,1]],1n,0,2,2,add(A,x,1,2,2));loop([[0,-1]],-1n,0,3,1,add(A,x,-1,3,1));
 return {cap,visits,pruned,capHits,maxSpan,contracted,found:found.slice(0,20)}
}
function search7(cap=512){
 const M=2187n,D=2048n,mp=[1n],dp=[1n];for(let j=1;j<=cap;j++){mp.push(mp[j-1]*M);dp.push(dp[j-1]*D)}
 const N=4096,mask=(1n<<4096n)-1n,rot=(x,k)=>{k=BigInt(((k*3875)%N+N)%N);return ((x<<k)|(x>>(4096n-k)))&mask};let x=(1n<<2048n)-1n;for(let [a,b,c] of [[0,10,11],[0,31,34],[0,3,9],[0,9,19]])x=rot(x,a)^rot(x,b)^rot(x,c);
 const rots=Array.from({length:cap+1},(_,j)=>rot(x,-j));let visits=Array(7).fill(0),pruned=Array(7).fill(0),branches=0,found=[],capHits=0,maxSpan=0,contracted=0;
 // partial occupancy exactly in categories -3..4, shifted by +3. All output bits correspond to rational midcell samples.
 function add(A,b,s,p,n){
   let C=Array(8).fill(0n),other=mask^b;
   for(let i=0;i<8;i++)if(A[i]){C[i]|=A[i]&other;if(i+s>=0&&i+s<8)C[i+s]|=A[i]&b;else if(A[i]&b)throw Error("category overflow")}
   for(let i=0;i<3-p;i++)if(C[i])return null;
   for(let i=5+n;i<8;i++)if(C[i])return null;
   return C
 }
 function loop(st,q,k,p,n,A){
   visits[st.length-1]++;let r=p+n;if(!r){if(q> -dp[k]&&q<dp[k]){contracted++;maxSpan=Math.max(maxSpan,k);found.push({terms:st.map(([j,s])=>[k-j,s]),num:String(q),den:String(dp[k])})}return}
   for(let j=k;j<=cap;j++){
      let partial=q*mp[j-k];if((partial<0n?-partial:partial)>=BigInt(r+1)*dp[j])break;
      if(j===cap)capHits++;
      let last=st[st.length-1][1],b=rots[j];
      if(p&&(j!==k||last===1)){let C=add(A,b,1,p-1,n);if(C)loop(st.concat([[j,1]]),partial+dp[j],j,p-1,n,C);else pruned[st.length]++}
      if(n&&(j!==k||last===-1)){let C=add(A,b,-1,p,n-1);if(C)loop(st.concat([[j,-1]]),partial-dp[j],j,p,n-1,C);else pruned[st.length]++}
   }
 }
 let A=Array(8).fill(0n);A[3]=mask;loop([[0,1]],1n,0,3,3,add(A,x,1,3,3));loop([[0,-1]],-1n,0,4,2,add(A,x,-1,4,2));
 return {cap,visits,pruned,capHits,maxSpan,contracted,found:found.slice(0,20)}
}
console.log(search5(512));console.log(search7(512));
```
