# The span-602 divisor cap is exactly 191 with the published phases through 67 frozen

The [cap-191 cover](https://github.com/eliottcassidy2000/math/blob/0761a11f01315d084c02a2b51361e2366c152c3b/research/gilbreath-three-sign-cubic-packet-divisor-cap-bracket.md) leaves the unrestricted minimum in {173,179,181,191}. It cannot be improved just by retuning the tail: **every cover of cap ≤181 must change at least one phase at an odd prime ≤67** from the published cover. With those phases fixed, the exact cap is 191. There are 47 uncovered half-offsets after the frozen prefix; the certificate searches 502,673 states at cap 181.

Instead of branching in prime order, choose an uncovered position with the fewest currently usable divisor phases. For each compatible prime choose its unique class through that position and delete the prime and everything it covers. The step exhausts all covers. Branching on a phase that hits nothing is unnecessary, since any unused prime can later take any legal phase. As a safe prune, add the maximum coverage each unused prime can contribute. The tuple (uncovered positions, unused primes) is a complete memoization key.

```js
const phase=[[3,2],[5,2],[7,6],[11,3],[13,1],[17,10],[19,18],[23,8],[29,10],[31,12],[37,19],[41,22],[43,21],[47,15],[53,8],[59,33],[61,60],[67,25],[71,12],[73,30],[79,70],[83,45],[89,77],[97,81],[101,51],[103,96],[107,41],[109,84],[113,62],[127,44],[131,99],[137,133],[139,2],[149,115],[151,108],[157,138],[163,120],[167,73],[173,46],[179,106],[181,24],[191,85]];
function remaining(prefix,cap){
 const E=[0,4,9,16,28,49,88,165,301],U=Array.from({length:300},(_,j)=>j+1)
  .filter(x=>!E.includes(x)&&!phase.some(([p,r])=>p<=prefix&&x%p===r));
 const P=phase.filter(([p])=>p>prefix&&p<=cap).map(([p])=>p),byU=U.map(()=>[]);
 const masks=P.map((p,j)=>Array.from({length:p},(_,i)=>i).filter(r=>!E.some(x=>x%p===r)).flatMap(r=>{
  const a=U.map((x,i)=>x%p===r?i:-1).filter(i=>i>=0);
  if(!a.length)return [];
  const mask=a.reduce((x,i)=>x|1n<<BigInt(i),0n);
  for(const i of a)byU[i].push([j,r,mask]);
  return [[r,mask]];
 }));
 const idx=new Map(U.map((_,i)=>[1n<<BigInt(i),i]));
 const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
 const seen=new Set();let nodes=0;
 function solve(unused,U){
  if(!U)return true;
  nodes++;const key=(BigInt(unused)<<BigInt(idx.size))|U;
  if(seen.has(key))return false;
  let gain=0;
  for(let j=0;j<P.length;j++)if(unused&(1<<j)){
   let b=0;for(const [,m] of masks[j])b=Math.max(b,pc(m&U));gain+=b;
  }
  if(gain<pc(U)){seen.add(key);return false}
  let opts;
  for(let z=U;z;z&=z-1n){
   const i=idx.get(z&-z),choices=byU[i].filter(([j])=>unused&(1<<j));
   if(!choices.length){seen.add(key);return false}
   if(!opts||opts.length>choices.length)opts=choices;
  }
  opts.sort((x,y)=>pc(y[2]&U)-pc(x[2]&U));
  for(const [j,,m] of opts)if(solve(unused^(1<<j),U&~m))return true;
  seen.add(key);return false;
 }
 return [solve((1<<P.length)-1,(1n<<BigInt(U.length))-1n),nodes,U.length];
}
if(String(remaining(67,181))!=="false,502673,47")throw Error("unexpected cover census");
```

This is a certified condition on any better CRT wheel, not an unrestricted lower bound at cap 181 and not a statement about actual consecutive endpoints.
