# A three-sign strict cubic-cancelling tape passes the prime wheel

At width eight and zero mixed rank, **three** minority signs are the minimum when the single-edit rank is two. The [virtual moment analysis](https://github.com/eliottcassidy2000/math/blob/8e9a090d3c2072c59a59bc016ef8cc3842ce5eb9/research/gilbreath-minimum-sign-quadratic-cubic-probe-transition.md) says such a cheapest rank-two row can cancel the cubic. Here is a worked **strict tape** doing so, with a full wheel certificate and a CRT progression force-covering every extra interior position.

Take half-gaps (4,5,7,12,21,39,77,136). The physical endpoint offsets are (0,8,18,32,56,98,176,330,602). All comparisons are strict; the only negative signs (right-minus-left) are (4,0), (4,3), (6,0). In the [width-eight rank test](https://github.com/eliottcassidy2000/math/blob/6467d6efe52a1fdbb11a7dbb3bc1a23afdc4041c/research/gilbreath-mixed-cancellation-real-strict-prime-windows.md) the top two signs differ, the four entries of the next test alternate, and both height-two pairs agree. Thus mixed rank is zero and single rank is two, precisely the minimum three-sign case. The signed coefficient polynomial is
```
−(1−z)^3(1−z^4).
```
It annihilates degrees zero through three and has quartic response −96. This is a *virtual polynomial probe* on the signed row, not the ordinary Gilbreath apex of a polynomial source.

## No local prime obstruction, even after forcing every omitted offset composite

The replay assigns one residue class to each odd prime through 211, avoids every endpoint, and covers each undesignated interior odd position by an explicit small divisor. This is a solved finite cover, not an optimality claim about its cap. The start is odd, so all other interior positions are even and composite. On the resulting progression n+Wj, every endpoint stays coprime to W; all primes not dividing W exceed 211 and cannot exhaust the residues of only nine endpoint forms. Thus the nine linear forms are simultaneously admissible. If the prime-tuples conjecture holds for them, this progression gives consecutive-prime windows with the exact minimum sign count and cubic cancellation. No small wheel prime can forbid it.

For an unconditional check I screened the first 2^22 starts of this progression. Exactly 192,508 survive endpoint sieving through 2011. Of those, two pass strong base two at the first five endpoints, but none passes at the first six: all starts have a composite endpoint. This does not rule out later representatives or alternate progressions. The existing [billion-range census](https://github.com/eliottcassidy2000/math/blob/ce16d07753699f69897b8716aa094c4eb5ae0d35/research/littlewood-gilbreath-zero-mixed-complete-prime-alphabet.md) also found the virtual rows, but none at its minimum sign price.

## Replay (Node.js)

```js
const X=[4,5,7,12,21,39,77,136],E=[0], phase=[[3,2],[5,2],[7,6],[11,10],[13,12],[17,2],[19,3],[23,8],[29,10],[31,1],[37,11],[41,40],[43,15],[47,13],[53,52],[59,33],[61,45],[67,24],[71,22],[73,2],[79,20],[83,32],[89,78],[97,74],[101,32],[103,47],[107,73],[109,96],[113,17],[127,18],[131,124],[137,46],[139,51],[149,108],[151,48],[157,135],[163,66],[167,166],[173,53],[179,35],[181,114],[191,30],[193,61],[197,141],[199,84],[211,65]];
for(const x of X)E.push(E.at(-1)+x);
let y=X.slice(),Q=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>+(i===j)));
const signs=[];
for(let u=1;u<=7;u++){
 const s=y.slice(1).map((w,i)=>w-y[i]);
 if(s.some(z=>!z))throw Error("tie");
 for(let i=0;i<s.length;i++)if(s[i]<0)signs.push([u,i]);
 Q=Q.slice(1).map((z,i)=>z.map((v,j)=>Math.sign(s[i])*(v-Q[i][j])));
 y=s.map(Math.abs);
}
if(JSON.stringify(signs)!=="[[4,0],[4,3],[6,0]]"||Q[0].join()!=="-1,3,-3,1,1,-3,3,-1")throw Error("signed row");
for(let k=0;k<=3;k++)if(Q[0].reduce((s,v,i)=>s+v*i**k,0))throw Error("moment");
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
if(n<=211n||E.some(e=>phase.some(([p])=>(n+2n*BigInt(e))%BigInt(p)===0n))||[...Array(E.at(-1)).keys()].some(x=>!E.includes(x)&&!phase.some(([p,r])=>x%p===r)))throw Error("cover");
if(screen(E,n,W,2**22).join()!=="192508,12566,837,52,3,2,0,0,0,0")throw Error("screen");
console.log("verified");
```
