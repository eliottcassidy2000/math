# One missing edge changes the Gilbreath voltage code into its complement

Continue the [Euler-conditioned lane test](https://github.com/eliottcassidy2000/math/blob/20efa99a2195cadf8582f58d9c96d105eb133da0/research/littlewood-gilbreath-prime-euler-conditioned-lane-budget.md) at eight lanes and 32 steps. Compare two promises about the smaller bank: all 32 labels distinct, or exactly 31 distinct. The full bank gives precisely the eight masks
`
0 51 85 102 153 170 204 255
`
and the one-defect bank gives precisely the other 248. These are supports over free binary tapes, not frequencies on primes. The eight-mask code consists of four repeated bits with even parity. Thus with the promise of at least 31 distinct labels, five independent linear tests on lane parities recognize full coverage: equality across each opposite pair, plus even parity of the first four. This includes the all-even mask on full tours. The one-defect promise excludes zero yet includes every singleton, so it requires eight reads to witness an odd lane (seven if the last may be inferred). In particular, the four-lane conclusion for a closed coarse walk does not extend simply by allowing one missed edge.

The actual prime sieve through 100 million finds 62 one-defect windows and four full tours, in a single overlapping cluster:
`
first prime    terminal prime   lane mask
75340487       75341221         153
75340501       75341269         204
75340541       75341293         102
75340561       75341303          51
`
Among the 62 one-defect windows, phase-specific witness budgets are 3,1,2,2,2,3,3,3. These are finite-prefix optima, not uniform estimates on primes. The first one-defect window still starts at 610763.

## Exact replay

Start in each of 16 coarse states, explore either named edge for 32 steps, disallow a second repeated edge. For every surviving walk compute the XOR of the endpoint labels in each lane. The coarse-state rule comes from the terminal-bank quotient; only a representative physical window per starting state is needed. This counts 65536 full and 843776 one-defect walks including all marked starts. As cross-checks, the parity of the voltage is the XOR of the endpoint labels of the missing and repeated edges, while its coarse projection is the XOR of the tails and heads of those two edges, by telescoping flow in the binary state coordinates.

~~~js
const n=8,L=32;
function v(u,e){let z=e;for(let r=1;r<=4;r++)for(let m=n-r,j=m;;j=(j-1)&m){z^=(((u>>((r+j)%n))&1)<<r);if(!j)break}return z}
let U=new Map;for(let u=0;u<256;u++)U.set(v(u,0),u);
let E=Array.from(U.keys()), next=[];for(let a of E){let u=U.get(a);for(let e of [0,1])next[a|e]=v((u>>1)|(((u&1)^e)<<7),0)}
let W=new Set,F=new Set,C=[0,0],bad=[],bag={};
function dfs(a,k,seen,dup,w){if(k===32){const d=dup>=0?1:0;C[d]++;(d?W:F).add(w);if(d){let miss=31-Math.clz32(~seen);let f=dup^miss^next[dup]^next[miss];if((f&30)!==v(w,0))throw Error([f,v(w,0)]);if(((w.toString(2).replace(/0/g,'').length^dup^miss)&1)!==0)throw Error('parity');if(w===0||!(w&(w-1)))bad.push([dup,miss,w]);}return}
for(let e=0;e<2;e++){let l=a|e,b=1<<l;if((seen&b)&&dup>=0)continue;dfs(next[l],k+1,seen|b,(seen&b)?l:dup,w^(e<<(k%8)))}}
for(let a of E)dfs(a,0,0,-1,0);
console.log({C,missing:Array.from({length:256},(_,i)=>i).filter(i=>!W.has(i)),F:[...F].sort((a,b)=>a-b),bad:bad.length,zero:bad.filter(x=>x[2]===0).length,singles:[...new Set(bad.map(x=>x[2]))]});
~~~

Prime sieve, using odd rank zero at prime 3. Find the exact fixed hitting budget by testing all 255 nonempty subsets; on the all-zero prefix of any adaptive witness search those same subsets must eventually meet all admissible supports, proving optimality also for feedback.

~~~js
const N=100000000,n=8,L=32;const c=new Uint8Array(N+1);for(let i=3;i*i<=N;i+=2)if(!c[i])for(let j=i*i;j<=N;j+=2*i)c[j]=1;
const P=[],x=[];for(let i=3;i<=N;i+=2)if(!c[i]){P.push(i);x.push((i>>1)&1)}
const bits=Uint8Array.from(x);const a=new Uint8Array(x.length-n);for(let i=0;i<a.length;i++){let v=x[i]^x[i+n];for(let r=1;r<=4;r++){let m=n-r,b=0;for(let j=m;;j=(j-1)&m){let t=r+j;b^=bits[i+(t===n?0:t)];if(j===0)break}v|=b<<r}a[i]=v}
const freq=new Int32Array(32);let distinct=0;for(let j=0;j<L;j++)if(freq[a[j]]++===0)distinct++;
let full=0,fullFirst=0,fullPairs=[]; const Q=Array.from({length:n},()=>new Map), B=Array(n).fill(0), unrestricted=Array.from({length:n},()=>new Map);let first=0,max=0,arg=0;
for(let i=0;i+L+n<=x.length;i++){
 let w=0;for(let j=0;j<n;j++)w|=(bits[i+j]^bits[i+L+j])<<j;
 let r=i%n;if(!unrestricted[r].has(w))unrestricted[r].set(w,P[i]);
 if(distinct>max){max=distinct;arg=P[i]}; if(distinct===L){full++;fullPairs.push([P[i],P[i+L+n-1],w]);if(!fullFirst)fullFirst=P[i]} if(distinct===L-1){B[r]++;if(!Q[r].has(w))Q[r].set(w,P[i]);if(!first)first=P[i]}
 if(--freq[a[i]]===0)distinct--;if(freq[a[i+L]]++===0)distinct++;
}
console.log({first,B,max,arg,counts:Q.map(m=>m.size),firstFull:unrestricted.map(m=>Math.max(...m.values())),full,fullFirst,fullPairs,hits:Q.map(x=>{let h=0;for(let k=1;k<=8;k++)for(let m=1;m<256;m++)if(m.toString(2).replace(/0/g,'').length===k&&[...x.keys()].every(w=>w&m))return [k,m]}),masks:Q.map(x=>[...x.keys()]),sample:[P[0],P.at(-1),P.length]});
~~~
