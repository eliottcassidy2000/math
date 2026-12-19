# The relaxed boundary code has an exact shortfall spectrum

[The linear min-plus boundary fold](https://github.com/eliottcassidy2000/math/blob/69f8a7565488584e1289a6d5cfd244e757ed1a27/research/gilbreath-boundary-code-linear-fold-and-158-ceiling.md) certifies the historical 158-step relaxed two-batch ceiling at 299,903. It normally throws away every nonminimal phase. Keep the short spectrum instead and count exactly how many phases any proposed reachable-phase restriction must remove to gain one step **at the same fixed cutoffs and prices**.

| First + formerly certified second batch | Weakest reserve; phase count | Next reserve; phase count | Reserve that still fails next append | Number of phases at or below that price |
|---|---:|---:|---:|---:|
| 62+96 | 8708; 1 | 8709; 4 | 8720 | 3312 |
| 63+95 | 8569; 4 | 8570; 16 | 8623 | 574651940 |
| 95+63 | 4034; 4 | 4035; 20 | 6047 | all 2^95 |

For the third split even the best phase has reserve only 4780; filtering can never buy the extra append there without also changing the price or the cutoff. For the first split simply removing the unique worst phase would only gain one pulse, not one append. [The fixed-cutoff reachability proof](https://github.com/eliottcassidy2000/math/blob/40b0f249a8c776fc327a26c89a2e7ba1a1c0748d/research/cauchy-gilbreath-cooling-syndrome-reachability-and-sharp-three-phase-test.md) shows that an unconditional exclusion is impossible: the useful test is conditional on a recorded cooling history. The counts here identify an exact target for that joint-state test; they do not supersede the later multistage schedules or prove that any low-reserve phase can be discarded.

## Counting fold

For each bit retain its distribution of costs, not just its cheapest cost. When two bits must agree, convolve the distributions with the common value fixed. When only their XOR is transmitted, convolve for each of the two preimages and add their coefficients. The underlying equality or XOR constraints are the same as in the published fold; each phase is unique at leaves and is counted once under recursion. The coefficient arithmetic uses integers.

For a band of D pulses above the optimum, truncate **each conditioned bit distribution** at D above its own minimum. A discarded assignment can be replaced by a minimum-cost assignment with the same interface bit, holding the remainder fixed; thus it cannot appear within the final band. At most D+1 distinct costs are stored per entry, with naive O(M(D+1)^2) arithmetic for dyadic period M. Keeping only the best two distinct levels instead is linear in M. For a target pulse price P, choosing D=P−minimum counts every phase that fails the strict reserve test.

```js
const profile=(()=>{
function checkpoint(){
const N=299903,A=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!A[p]){if(p>2)P.push(p);for(let j=p*p;j<=N;j+=p)A[j]=1}
const B=new Uint16Array(P.length);let D=0;for(let j=1;j<P.length;j++){let c=(P[j]-P[j-1])/2;D=0;for(let i=0;i<j;i++){const a=c;c=Math.abs(c-B[i]);B[i]=a;if(a>1)D=i+1;}}
return Array.from(B.subarray(D,P.length-1));
}
const price=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2;

function top(C,k,D){
 const M=C.length,one=[[0,1n]];
 const plus=(A,B)=>best(A.flatMap(([x,u])=>B.map(([y,v])=>[x+y,u*v])));
 function best(A){const a=new Map;for(const [x,w] of A)a.set(x,(a.get(x)??0n)+w);const m=Math.min(...a.keys());return [...a].filter(([x])=>x<=m+D).sort((q,r)=>q[0]-r[0]);}
 if(k===0)return C.reduce((s,p)=>plus(s,p[0]),one);
 if(k===M)return C.reduce((s,p)=>plus(s,best([...p[0],...p[1]])),one);
 const H=M/2,B=[];
 for(let i=0;i<H;i++){
  const [a,b]=C[i],[c,d]=C[i+H];
  B.push(k<=H?[plus(a,c),plus(b,d)]:[best([...plus(a,c),...plus(b,d)]),best([...plus(a,d),...plus(b,c)])]);
 }
 return top(B,k<=H?k:k-H,D);
}
function profile(u,k,D){
 const M=2**Math.ceil(Math.log2(k));
 let v=u;for(let r=0;r<k;r++){const w=[0];for(const x of v)w.push(w.at(-1)^x);v=w;}
 const C=Array.from({length:M},()=>[0,0]);
 for(let i=0;i<v.length;i++)C[i%M][v[i]^1]++;
 return top(C.map(pair=>pair.map(x=>[[x,1n]])),k,D).map(([x,w])=>[x,String(w)]);
}

const B=checkpoint(),results=[];
for(const [k,D] of [[62,12],[63,54],[95,2013]]){let a=0,c=0;while(c<=price(k)&&a<B.length)c+=B[a++];let v=profile(B.slice(a),k,D);results.push([k,a,v[0],v[1],v.at(-1),v.reduce((s,x)=>s+BigInt(x[1]),0n).toString()]);}
return results;

})();
const want=[[62,7907,[8708,"1"],[8709,"4"],[8720,"1155"],"3312"],
 [63,8023,[8569,"4"],[8570,"16"],[8623,"91749552"],"574651940"],
 [95,17260,[4034,"4"],[4035,"20"],[4780,"4"],"39614081257132168796771975168"]];
if(JSON.stringify(profile)!==JSON.stringify(want))throw Error(JSON.stringify(profile));
console.log(profile);
```
