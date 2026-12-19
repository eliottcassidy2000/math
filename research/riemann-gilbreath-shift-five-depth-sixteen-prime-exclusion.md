# The depth-sixteen shift-five extremizer is excluded through 10^16

[Littlewood's exact admissible computation](https://github.com/eliottcassidy2000/math/blob/8fdcd941d36d2b0592163b7cee262b87a1f00c98/research/littlewood-gilbreath-row-zero-cold-shift-five-depth-sixteen.md) gives a unique common first-hit word at positive depth 16, shift five, row zero counted and ordinary gap cap 16. Its span is 200 and both final heights are 2. I find **no start at most 10^16** at which its 23 required sites are all prime. This excludes actual consecutive-prime realizations in that range even after allowing arbitrary prime interlopers. It does not exclude larger caps, larger starts, or other depths.

The word is (1,2,3,3,6,1,2,3,4,5,6,7,8,7,6,6,3,5,6,7,8,1). The wheel through 37 leaves 118,800 start classes modulo 7,420,738,134,810. In each class write the start as v+Mt and test the additional wheel directly on the small quotient t. This keeps integer arithmetic exact: the residue tests use (v mod p)+(M mod p)t before reducing modulo p, and only the final reconstruction uses BigInt.

For starts above 997, the 37-wheel leaves 160,092,121 candidates through the claimed bound. The wheel through 997 leaves just **58**, and each has at least one required site with a base-two strong compositeness witness. Trial division checks starts ≤997 separately so equality to a sieve prime cannot produce a false exclusion. Base two is used only to disprove primality, not to certify it.

```js

const off=[0,2,6,12,18,30,32,36,42,50,60,72,86,102,116,128,140,146,156,168,182,198,200],X=10n**16n;
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
const P=[];for(let p=2;p<=997;p++)if(prime(p))P.push(p);
const ok=p=>{let a=new Uint8Array(p).fill(1);for(let o of off)a[(p-o%p)%p]=0;return a};
let M=1,V=[0];
for(let p of P.filter(p=>p<=37)){const a=ok(p),W=[];for(let v of V)for(let j=0;j<p;j++){const z=v+j*M;if(a[z%p])W.push(z)}V=W;M*=p}
const small=[];for(let i=3;i<=997;i+=2)if(off.every(o=>prime(i+o)))small.push(i);
const E=P.filter(p=>p>37),B=E.map(p=>M%p),A=E.map(ok),S=BigInt(M);
let surv=[],checked=0,c0=0,max=0;
function mr(N){let d=N-1n,j=0,a=2n,w=1n;while(!(d&1n)){d>>=1n;j++;}for(;d;d>>=1n,a=a*a%N)if(d&1n)w=w*a%N;if(w===1n||w===N-1n)return true;while(--j){w=w*w%N;if(w===N-1n)return true;}return false}
for(let v of V){const m=Number((X-BigInt(v))/S),R=E.map(p=>v%p);
 outer:for(let x=0;x<=m;x++){
  if(!x&&v<=997)continue;c0++;
  for(let j=0;j<E.length;j++)if(!A[j][(R[j]+x*B[j])%E[j]]){if(E[j]>max)max=E[j];continue outer}
  checked++;const s=BigInt(v)+S*BigInt(x);if(off.every(o=>mr(s+BigInt(o))))surv.push(String(s));
 }
}
if(V.length!==118800||c0!==160092121||checked!==58||small.length||surv.length)throw Error('replay mismatch'); console.log({M,classes:V.length,small,checked,c0,max,surv});

```
