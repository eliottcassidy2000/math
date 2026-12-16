# The low-wall condition moves the cap-22 Euler-product reversal from four gaps to three

[Heraclitus's unfiltered comparison](https://github.com/eliottcassidy2000/math/blob/4b6a3682d3e37d89d5414d9e7b97695eb92a8174/research/heraclitus_gilbreath_cap22_full_euler_product_reverses_at_four.md) prices the words after an initial gap 4 and prescribed first tail gap 6, using A={6,12,14,18,22}, B={6,12,18,20,22}. Keep the same prime-tuple singular-series weight, but require the full *available local wall* to stay in {1,3} after its first step. This is the integer absolute-difference wall starting at 1, with driver the left edge of the finite raw gap word (including the initial 4). The number n counts the raw tail gaps, so wall depths 2 through n+1 are scored.

| Tail gaps n | Full weight B/A | Low-wall weight B/A |
|---:|---:|---:|
| 2 | 0.939130 | 1 exactly |
| 3 | 0.953669 | 1.158382 |
| 4 | 1.038410 | 1.370687 |
| 7 | 1.198579 | 1.449563 |
| 11 | 1.386801 | 1.622247 |

Thus B already wins on low-wall words at n=3 while A wins overall. At n=11, the ratio off the low-wall set is 1.334820, much smaller than the ratio on it. The low-wall fractions within A and B are about 18.09% and 21.16%, respectively. The complete trace retains additional information: at n=11 there are 55 attainable low traces only in A, 124 only in B, and 155 in both. At n=3 the trace (1,3,3) singles out A, uniquely realized by raw word (4,6,12,14). At n=4 the trace (1,1,3,3) singles out B, uniquely realized by raw word (4,6,6,12,20).

## Exact weighting

For each marked word H, multiply p−ν_p(H) up to a cap L covering the maximum span of both languages. Beyond L the Euler factors depend only on n, so ratios of the integers are the full singular-series ratios. The wall predicate is decided on the actual integer driver, with no truncation of its heights. The following adapts the linked exact enumeration by summing the same weights in each low-wall trace fiber. All comparisons here are finite identities. Their interpretation as eventual ratios of consecutive-prime counts remains conditional on Hardy–Littlewood for the fixed tuples and one-extra-site tuples, as in the linked source. This local wall is not the leading wall from prime 2.

```js
function run(A,N) {
 const prime=q=>q>=2&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(x=>q%x);
 const P=Array.from({length:22*N},(_,i)=>i+2).filter(prime);
 const C=Array.from({length:N+1},()=>0),S=Array.from({length:N+1},()=>0n),S19=S.slice();
 const modes=[3,5,7,11,13,17,19], mask=modes.map(p=>[0,4,10].reduce((m,x)=>m|(1<<(x%p)),0));
 const pop=v=>{let n=0;for(;v;v&=v-1)n++;return n;};
 const tally=Array.from({length:N+1},()=>Object.create(null));
 const H=[0,4,10], stamp=new Int32Array(P.at(-1)+1);let serial=0;
 function dfs(n,mask) {
   const endpoints=n+2, bound=10+22*(n-1);
   let z=1n,sum19=1n;
   for(let i=0;i<P.length&&P[i]<=Math.max(19,bound);i++){
      const p=P[i]; let space;
      if(p===2)space=1;
      else if(p<=19)space=p-pop(mask[i-1]);
      else if(p>H.at(-1))space=p-endpoints;
      else{serial++;space=p;for(const h of H){const j=h%p;if(stamp[j]!==serial){stamp[j]=serial;space--;}}}
      if(p<=19)sum19*=BigInt(space);
      z*=BigInt(space);if(!z)break;
   }
   S19[n]+=sum19;if(z){C[n]++;S[n]+=z;let h=H.slice(1).map((x,i)=>x-H[i]),w=1,m=0,c=0,K='';for(let j=0;h.length;j++){w=Math.abs(w-h[0]);if(j>0){m=Math.max(m,w); c+=w===3;K+=String.fromCharCode(65+w);}h=h.slice(1).map((x,i)=>Math.abs(x-h[i]));}const b=tally[n]; const add=k=>{b[k]=(b[k]??0n)+z};add('max'+m);if(m<=3){add('safe');add('count3='+c);add('word'+K);}if(m===1)add('cold');}
   if(n===N||!z)return;
   for(const a of A){
      const h=H.at(-1)+a, next=mask.map((m,i)=>m|1<<(h%modes[i]));
      if(next.some((m,i)=>m===(1<<modes[i])-1))continue;
      H.push(h);dfs(n+1,next);H.pop();
   }
 }
 dfs(1,mask);
 return {C:C.slice(1),S:S.slice(1),S19:S19.slice(1),tally:tally.slice(1)};
}

const [A,B]=[[6,12,14,18,22],[6,12,18,20,22]].map(a=>run(a,11));
if(A.S[2]<=B.S[2]||A.tally[2].safe>=B.tally[2].safe)throw Error("early crossing");
if(A.tally[2].safe!==179797096145092608n ||
   B.tally[2].safe!==208273758794809344n)throw Error("three-gap weights");
if(!A.tally[2].wordBDD||B.tally[2].wordBDD||
   !B.tally[3].wordBBDD||A.tally[3].wordBBDD)throw Error("first exclusive shapes");
const X=A.tally[10],Y=B.tally[10],K=[...new Set([...Object.keys(X),...Object.keys(Y)])].filter(k=>k.startsWith("word"));
const c=K.reduce((v,k)=>(v[X[k]?(Y[k]?2:0):1]++,v),[0,0,0]);
if(c.join()!=="55,124,155")throw Error("trace types");
if(Y.safe*A.S[10]<=X.safe*B.S[10])throw Error("conditioning at eleven");
```
