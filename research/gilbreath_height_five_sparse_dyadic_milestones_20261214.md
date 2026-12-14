# Sparse dyadic milestones exclude height five through 8,388,609 wall depths

This is a finite extension of the exact height-five obstruction, not a new asymptotic rate. The argument does not construct any of the deep integer difference rows and does not have to compute the intervening black/white bits. Compare [the linear height-five census](https://github.com/eliottcassidy2000/math/blob/36bd981d6514f31aa8474d14da926d46b45bb17f/research/gilbreath_height_five_mod_three_bridge_linear_census_20261214.md), which covers the first 1,048,575 wall depths by reading more of the tape.

Use the [crossed two/three separator](https://github.com/eliottcassidy2000/math/blob/57243fff0dd8a8c4bbc7dd3951ed8e76719bee77/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md). Odd wall outputs above 1 from a height-five origin are impossible. For an even wall index N, let s be its latest earlier odd wall depth. If a cell in row two at q has height not divisible by 3 and N−s≤q≤s−2, no height-five route can reach the wall above 1.

For Q=2^k, search only the first 32 depths from each of 4Q,5Q,6Q,7Q,8Q, reading the parity at a depth n by XOR of the top indicators at offsets that are submasks of n. This just invokes Rule 90, without a periodic extension of the prime tape. Keep the first odd wall depth of each band. Between those milestones, the latest odd s cannot be earlier than the previous milestone, so N−s is at most the largest successive milestone gap w. Search row two for the first entry q≥w not divisible by 3, and compare q+2 with the first milestone. A single row-two cell excludes the entire scale when q+2 is no later than that first milestone.

The search succeeds at every scale k=5,…,20. The first milestone is 129 and the last is 8,388,609. Before 129, direct differences show every wall cell is binary, and at the last milestone (an odd bit) the height-five case is already excluded. For example at k=20, all milestone increments over the five nominal depths are (0,0,2,1,1), q=1,048,578 and the row-two height there is 5. It covers the entire block up to the last milestone, not merely the endpoints probed. All of this is unconditional finite computation on the actual consecutive primes, without a boundedness assumption on the other gaps.

The start offsets have ≤5 set bits and m∈{4,…,8} has ≤3. Thus each milestone probe reads at most a fixed number of labels independently of k. There are only O(log N) probes once the prime inventory is available (at most five banks of 32 probes per scale). The integers at row two use a short direct local read. There is no claim here of a sublinear way to *obtain* the required prime-index inventory, or a proof that every untested scale has these witnesses.

```js
function test(K=23,B=32){const need=2**K+128;let lim=Math.ceil(need*(Math.log(need)+Math.log(Math.log(need))))+100;
 const sieve=new Uint32Array((lim>>>6)+2), P=(n)=>!!(sieve[n>>>6] & (1<<((n>>>1)&31)));
 for(let p=3;p*p<=lim;p+=2)if(!P(p))for(let j=p*p;j<=lim;j+=2*p)sieve[j>>>6]|=1<<((j>>>1)&31);
 const ps=new Uint32Array(need),g=new Uint8Array(need-1);let i=0;
 for(let j=3;i<need&&j<=lim;j+=2)if(!P(j)){if(i)g[i-1]=((j-ps[i-1])>>1)&1;ps[i++]=j;}
 if(i<need)throw Error("inventory");
 const W=(n)=>{let t=0;for(let j=n;;j=(j-1)&n){t^=g[j];if(j===0)return t;}};
 const D2=j=>Math.abs(Math.abs((ps[j+3]-2*ps[j+2]+ps[j+1])/2)-Math.abs((ps[j+2]-2*ps[j+1]+ps[j])/2));
 let a=[],last=-1;
 for(let k=5;k<=K-3;k++){let Q=2**k;let r=[];for(let m=4;m<=7;m++){
   let d=m*Q;while(d<m*Q+B&&!W(d))d++;if(d>=m*Q+B)throw Error("missing black at "+[k,m]);r.push(d);
 }
 let next=8*Q;while(next<8*Q+B&&!W(next))next++;
 const w=Math.max(...r.slice(1).map((y,j)=>y-r[j]),next-r[3]);let q=w;while(! (D2(q)%3))q++;
 if(q+2>r[0])throw Error("mixed certificate failed "+[k,w,q,r[0]]);
 a.push([k,r.map((s,j)=>s-(4+j)*Q),w,q,D2(q),r[0],next]);last=next;}
 return {lim,count:need,lastPrime:ps.at(-1),a,last};
}
let prime=[];for(let j=3;prime.length<131;j+=2){let ok=true;for(let d=3;d*d<=j;d+=2)if(j%d===0){ok=false;break;}if(ok)prime.push(j);}
let x=prime.slice(1).map((p,i)=>(p-prime[i])/2);
for(let i=0;i<129;i++){if(x[0]>1)throw Error("early wall");x=x.slice(1).map((v,j)=>Math.abs(v-x[j]));}
const result=test();
if(result.last!==8388609||result.lastPrime!==148950619||result.a.length!==16)throw Error("milestone inventory");
console.log(result);
```
