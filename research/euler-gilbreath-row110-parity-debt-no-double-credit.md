# Count overlapping displacement debt once: 1,743 extra edits

The [minimum-parity wheel endpoint debt](https://github.com/eliottcassidy2000/math/blob/65a8d0aee4be099bd96d3c99e20a71bed0b3d125/research/shannon-gilbreath-row110-minimum-global-parity-wheel-endpoint-debt.md) proves at least 1,739 extra even edits on the 262,144-gap prefix under the tests {3,5,7,11}. The relaxed budget there can credit both affected segments for revoking the same marked-site constraint. Keeping the shared mark gives **at least 1,743 extra sites**, hence **5,839 total changed magnitudes**. The same endpoints and one of the 192 minimum nonzero parity masks are required. Replacement heights are arbitrary positive integers.

For a given mask let D be its initial debt, L_i≥0 the loss if the ith marked-site constraint is discarded, and E_j the largest downward even change at unmarked site j. Divide the unmarked positions into consecutive segments between marks, including both ends. An edit set of size k can retire at most the sum of its E_j plus L_i for each mark touched by a nonempty adjacent segment, counted **once**.

For any positive integer price lambda, compute V(lambda), the maximum credit less lambda times the number of edits. A segment has an empty option price zero. If nonempty, its optimal net height credit is the sum of all positive E_j−lambda, or max(E_j−lambda) if none are positive. This is −infinity for a truly empty segment. The two-state path DP records whether the preceding segment is nonempty. On appending a segment, add the intervening L_i iff at least one adjacent segment is nonempty. This computes V exactly in the conservative endpoint-debt model; it does not claim the credits can be realized simultaneously by a prime tape.

The endpoint condition requires D≤V(lambda)+lambda k, giving k≥ceil((D−V(lambda))/lambda). Search prices only to improve this lower bound; every tried positive price is independently valid and price optimality is not needed. At the limiting phase (59,91), the replay uses lambda=2310, D=4094156, V=69358. The conservative unrounded lower bound is 1742.3367..., and no phase gives a smaller rounded certificate. This improves a finite necessary condition only within the minimum-parity family. It neither excludes all such echoes with extra edits nor addresses global Gilbreath renewal.

## Replay

```js
const N=262144,S=new Uint8Array(3800000),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let j=p*p;j<S.length;j+=p)S[j]=1}
if(P.at(-1)!==3681151)throw Error("sieve");
const raw=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),E=raw.map(x=>2*Math.floor((x-1)/2)),baseHist=new Int32Array(100);for(let e of E)baseHist[e]++;
const Q=[3,5,7,11,13,17,19,23,29,31],panels=[1,2,4,3,7,15,31,1023];let best=panels.map(()=>[Infinity]),min=panels.map(()=>Infinity),positive=panels.map(()=>0),covers=[];
function seg(a,b){let m=0;for(let i=0;i<Q.length;i++){let p=Q[i],v=0;if(a+2<p)continue;for(let j=a+2;j<=b+1;j++)v|=1<<(P[j]%p);if((v>>>1)===2**(p-1)-1)m|=1<<i}return m}

let minimum=Infinity,wit;
function dp(segs,loss,l){let u=0,v=-Infinity;
 for(let i=0;i<segs.length;i++){
  let E=segs[i],pos=-Infinity;if(E.length){pos=Math.max(...E)-l;if(pos>0)for(const e of E)if(e>l)pos+=e-l; if(pos>Math.max(...E)-l)pos-=Math.max(...E)-l;}
  const L=loss[i]??0,nu=Math.max(u,v+L),nv=Math.max(u,v)+L+pos;
  u=nu;v=nv;
 }return Math.max(u,v);
}
for(let r=0;r<32;r++)for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
 let R=[r+32*a,r+32*b],J=[];for(let j=R[0];j<N;){J.push(j);let k=j%128;j+=k===R[0]?R[1]-R[0]:128+R[0]-R[1]}
 const masks=[],segs=[Array.from(E.subarray(0,J[0]))];for(let i=0;i<J.length;i++){
  let j=J[i],k=J[i+1]??N;segs.push(Array.from(E.subarray(j+1,k)));if(i+1<J.length)masks.push(seg(j,k));
 }
 let loss=[],debt=0;
 for(let i=0;i<J.length;i++){let g=raw[J[i]],M=1,m=(masks[i-1]||0)&(masks[i]||0)&15;for(let z=0;z<4;z++)if(m>>z&1)M*=Q[z];let k=Math.floor((g-1)/M);if(!(k&1))k--;let l=k>=1?-k*M:M,free=1-g;if(!(free&1))free++;debt+=l;loss.push(l-free);}
 // λ close to the point at which no profitable segment remains is enough; use ternary on the concave envelope in 1/λ.
 let lo=1,hi=2*Math.max(...loss)+100;const score=l=>(debt-dp(segs,loss,l))/l;
 while(hi-lo>4){let l=lo+Math.floor((hi-lo)/3),u=hi-Math.floor((hi-lo)/3);if(score(l)<score(u))lo=l;else hi=u;}
 let bnd=-Infinity,lam=0;for(let l=lo;l<=hi;l++){let s=score(l);if(s>bnd){bnd=s;lam=l;}}
 if(Math.ceil(bnd)<minimum){minimum=Math.ceil(bnd);wit=[R,lam,debt,bnd,dp(segs,loss,lam)];}
}
if(minimum!==1743||String(wit.slice(0,3))!=="59,91,2310,4094156"||wit[4]!==69358)throw Error("replay");console.log({minimum,wit});
```
