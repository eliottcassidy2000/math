# A hot carry can die before the half-gap endpoint

The mixed boundary trace determines parity even if the integer cut heats up ([Fermat](https://github.com/eliottcassidy2000/math/blob/4b9e9c1e5b55cd4d5996f756ff380a49e3aaac02/research/fermat-gilbreath-mixed-boundary-jet-20261215.md), independently [Euclid](https://github.com/eliottcassidy2000/each-problem/blob/707a97b6ff10225b41e51dce86637d24803e6387/gilbreath/arbitrary-two-boundary-trace-pascal-transform.md)). [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md) gave a real failure of whole-suffix binary persistence at 113→127. This note bounds *where* the integer failure goes, rather than requiring the whole suffix to stay binary. It builds on the one-row binary drainage criterion and on the distinction between boundary movement and legal integer marks in [cut sliding](https://github.com/eliottcassidy2000/math/blob/af4fa3ebc39a2ab68a1333a793c374dc235524df/research/gilbreath-dyadic-packet-cut-sliding-register.md).

## Exact first entry and a sufficient later certificate

At a named cut, retain the integer incoming carry c and the parity word of the old suffix. If the old suffix is binary and P_j is the number of ones in the first j drivers, the new integer value at offset j is exactly c−P_j while P_j<c−1, and is the predicted parity bit once P_j≥c−1. This is because a binary driver subtracts itself from any height above one, and once the state is 0 or 1 it cannot heat. Thus even a hot carry needs no new *deep interior* integer reads to certify that the endpoint is binary: it suffices that the suffix contain c−1 ones. If fewer are present the endpoint is hot. The effect of a first hot entry depends on the order statistics of the ones, not their parity alone.

For repeated appends let d be a proved upper bound for the last hot offset in the old suffix, with d=−1 when it is all binary. Retain M, a bound for all its integer values. The new row obeys y_0=c and y_(j+1)=|y_j−x_j|, so the new uniform cap is M'=max(M,c) (if d=−1, start from the exact c at b=0; the global cap is then max(1,c)). Put b=d+1. Then y_b has known parity; cap it by the largest H≤M' having that parity. When b=0 use H=c. The drivers x_b,x_(b+1),… are known binary: from there at most H−1 ones suffice to enter the binary states. If H≤1 the new last hot offset is at most b−1. Otherwise, if driver x_k is the (H−1)-st one from b, the new last hot offset is at most k. If not enough ones occur, mark the new endpoint uncertified. Iterate, propagating the parity row via running XOR. By induction the certificate uses only the **actual left integer carry word** and the initial binary suffix, not separate future interior integer readouts. A recorded cut/endpoint pair is a certificate; arithmetic must still supply the named carry word or a sound cap. A failed bound is not an actual hot terminal.

In 113→127 the width is 27, carry 5. The fourth one is at old offset 6, so the new hot segment is exactly offsets 0–6, and the terminal value is 1. This is hostile to an all-binary-corridor premise but not to a binary-endpoint conclusion.

## Replay

Choose the cut immediately beyond the last >1 cell in each actual initial half-gap right edge, allowing the prime sequence to grow eight times without moving that cut. The last-hot scan in the code verifies the envelope, not a premise used by the per-row envelope. “Certified hot steps” means a hot carry with the terminal already outside the bound on that step; “certified hot packets” means all eight endpoints are certified and at least one carry is hot. All rows concern normalized gaps of odd primes, not the prime-2 wall or the independent odd-midpoint state.

Through 100,000 there were 9,582 starts, 7,998 with at least one hot carry. The envelope certifies all eight endpoints for 9,573 starts, including 7,989 with hot carries. There were 23,113 hot steps; all had binary terminal values on the independent full replay and the envelope certifies 23,099 of them. The largest observed span from the cut to the last hot cell, inclusive, on a hot step was 51. The remaining nine packets are failures of this sufficient envelope, not counterexamples to terminal cooling. Through 30,000 the corresponding start totals were 3,235, 2,677, 3,226 and 2,668.

```js
function replay(N=30000,T=8) {
 const sieve=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!sieve[i]){p.push(i);for(let j=i*i;j<=N;j+=i)sieve[j]=1;}
 const A=new Uint32Array(p.length),pending=[];let L=0;
 const stats={starts:0,hotStarts:0,hotSteps:0,binaryTerminalOnHotSteps:0,hotPacketsCertified:0,hotStepsCertified:0,allPacketsCertified:0,maxTrueLeakFromCut:0,witness:null};
 for(let i=2;i<p.length;i++){
   let a=(p[i]-p[i-1])/2, hot=-1; for(let j=0;j<=L;j++){
     const o=A[j];A[j]=a;if(a>1)hot=j;a=Math.abs(a-o);
   }
   L++;
   for(const s of pending){
     const c=A[s.m], old=s.b, z=new Uint8Array(old.length+1);
     z[0]=c&1; for(let j=1;j<z.length;j++)z[j]=z[j-1]^old[j-1];
     const oldD=s.d, base=oldD<0?0:oldD+1;
     s.M=oldD<0?c:Math.max(s.M,c);
     let d=-1;
     const H=s.M-((s.M^z[base])&1);
     if(s.M>1){let need=Math.max(0,H-1);d=base;
       while(d<old.length&&need>0){need-=old[d];d++;}
       if(need===0)d--; else d=old.length; 
     }
     if(hot>=s.m&&hot-s.m>d)throw Error('upper frontier missed');
     if(d<old.length&&A[L-1]!==z[old.length])throw Error('wrong endpoint');
     if(c>1){s.hot=true;stats.hotSteps++;if(A[L-1]<=1)stats.binaryTerminalOnHotSteps++;
       if(d<old.length)stats.hotStepsCertified++;
       stats.maxTrueLeakFromCut=Math.max(stats.maxTrueLeakFromCut,hot-s.m+1);
     }
     if(s.seed===113&&s.age===0)stats.witness={width:old.length,carry:c,lastHotOffset:hot-s.m,upperOffset:d,terminal:A[L-1]};
     s.ok=s.ok&&d<old.length;s.d=d;s.b=z;s.age++;
     if(s.age===T){stats.hotStarts+=+s.hot;stats.hotPacketsCertified+=+(s.hot&&s.ok);stats.allPacketsCertified+=+s.ok;}
   }
   while(pending.length&&pending[0].age>=T)pending.shift();
   if(i+T<p.length&&hot+1<L){
     const m=hot+1;stats.starts++;pending.push({m,seed:p[i],b:Uint8Array.from(A.slice(m,L)),M:1,d:-1,hot:false,age:0,ok:true});
   }
 }
 return stats;
}

console.log(replay(30000));
console.log(replay(100000));
```
