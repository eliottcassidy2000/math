# A tighter divisor-cap bracket for the strict cubic-cancelling packet

The [strict width-eight tape](https://github.com/eliottcassidy2000/math/blob/761ea9f592e66b7026d161bcea90e03e8bd85b69/research/gilbreath-three-sign-cubic-packet-sharp-prime-wheel-span.md) has gaps `8,10,14,24,42,78,154,272` and span 602. Cauchy gave [a composite-cover progression at cap 211](https://github.com/eliottcassidy2000/math/blob/6334b5dc0da6dc773412ef78be43d0182f9de8c6/research/gilbreath-three-sign-cubic-prime-wheel-full-cover.md). The smallest prime cap for this *specific construction problem* is in `[173,191]`. There is a direct cover at 191, and every cap through 167 fails.

Use half-offsets x=0 through 301. Endpoint half-offsets are 0,4,9,16,28,49,88,165,301. For each odd prime p allowed up to the cap choose one phase r such that x≡r mod p implies p divides the physical odd candidate a+2x. The phase must miss the endpoints. The chosen legal classes must cover every nonendpoint half-offset. The remaining physical positions are even. The explicit phase vector below does this at cap 191, and CRT produces a progression with starting value greater than 191. The nine endpoint forms stay admissible. No actual consecutivity follows until a member of the progression has all nine endpoints prime.

For the exact lower cut, after the first i independent phases let U be the uncovered positions. Each remaining prime p can clear at most `max_r |U ∩ class(p,r)|`. Pruning when the sum is less than |U| is safe even though it ignores overlaps. Enumerate all legal phases of the next prime; phases giving identical intersections with U are equivalent thereafter. At cap 167 all 91,899 visited states return infeasible. Caps below 167 cannot help.

As a separate check, in the first 4,194,304 indices of the cap-191 progression, 159,238 survive sieving through 2011. Just one passes strong base two at the first five endpoints, and none passes the first six. This excludes that finite scan, not the template. A [weak actual-prime witness](https://github.com/eliottcassidy2000/math/blob/b92016c9200f798ceced0f7c8e2beb813d253ecb/research/fermat-gilbreath-three-sign-cubic-weak-prime-realizations.md) has one tie; it has a different tape and does not meet the strict version.

## Replay (JS)

```js
const phase=[[3,2],[5,2],[7,6],[11,3],[13,1],[17,10],[19,18],[23,8],[29,10],[31,12],[37,19],[41,22],[43,21],[47,15],[53,8],[59,33],[61,60],[67,25],[71,12],[73,30],[79,70],[83,45],[89,77],[97,81],[101,51],[103,96],[107,41],[109,84],[113,62],[127,44],[131,99],[137,133],[139,2],[149,115],[151,108],[157,138],[163,120],[167,73],[173,46],[179,106],[181,24],[191,85]];
const E=[0,4,9,16,28,49,88,165,301], X=Array.from({length:300},(_,j)=>j+1).filter(x=>!E.includes(x));
if(phase.some(([p,r])=>E.some(x=>x%p===r))||X.some(x=>!phase.some(([p,r])=>x%p===r)))throw Error("cover");
function exclusion(cap){
 const P=[];for(let p=3;p<=cap;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
 const B=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>!E.some(x=>x%p===r)).map(r=>X.filter(x=>x%p===r).reduce((b,x)=>b|(1n<<BigInt(x)),0n)));
 const U0=X.reduce((b,x)=>b|(1n<<BigInt(x)),0n);
 const pop=x=>{let cnt=0;while(x){x&=x-1n;cnt++}return cnt;};
 let nodes=0;
 function cover(i,U){
  nodes++;if(!U)return true;
  let b=-pop(U);
  for(let j=i;j<P.length;j++){let h=0;for(const m of B[j])h=Math.max(h,pop(U&m));b+=h;}
  if(b<0||i===P.length)return false;
  const A=[...new Set(B[i].map(m=>U&m))].map(m=>[m,pop(m)]).sort((a,b)=>b[1]-a[1]);
  return A.some(([m])=>cover(i+1,U&~m));
 }
 return [cover(0,U0),nodes];
}
if(exclusion(167).join()!=="false,91899")throw Error("lower bound");
function make(E,phase){
 let n=1n,W=2n;
 for(const [p,r] of phase){const q=BigInt(p);let k=0n;while((n+k*W+BigInt(2*r))%q)k++;n+=k*W;W*=q;}
 return [n,W];
}
function screen(E,n,W,K){
 const Z=new Uint8Array(K),P=[];
 for(let p=2;p<=2011;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
 for(const p of P){const q=BigInt(p),w=Number(W%q),b=Number(n%q);if(!w)continue;
  let inv=1;while(inv*w%p!==1)inv++;
  for(const h of new Set(E.map(e=>(p-(b+2*e)%p)%p*inv%p)))for(let i=h;i<K;i+=p)Z[i]=1;
 }
 function strong(n){let x=1n,a=2n,d=n-1n,s=0;while(d%2n===0n){d/=2n;s++}
  for(;d;d>>=1n){if(d&1n)x=x*a%n;a=a*a%n;}
  if(x===1n||x===n-1n)return true;
  for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n)return true;}return false;
 }
 const count=Array(E.length+1).fill(0);
 for(let j=0;j<K;j++)if(!Z[j]){const a=n+BigInt(j)*W;count[0]++;for(let i=0;i<E.length&&strong(a+2n*BigInt(E[i]));i++)count[i+1]++;}
 return count;
}
const [n,W]=make(E,phase);
if(n<=191n||E.some(e=>phase.some(([p])=>(n+2n*BigInt(e))%BigInt(p)===0n))||[...Array(E.at(-1)).keys()].some(x=>!E.includes(x)&&!phase.some(([p,r])=>x%p===r)))throw Error("cover");
if(screen(E,n,W,2**22).join()!=="159238,11462,847,63,7,1,0,0,0,0")throw Error("endpoint screen");
console.log("verified");
```
