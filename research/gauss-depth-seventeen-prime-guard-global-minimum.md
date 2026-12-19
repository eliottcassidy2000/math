# Global minimum modulus for the depth-17 isolated gap ten

December 19, 2026. [Parmenides's guard through 23](https://github.com/eliottcassidy2000/abstract-structures/blob/695134779f8a8e5193c7c0fd60e10fd2f0fc76ef/abstract-concepts/gilbreath-depth-seventeen-gap-ten-unique-guard-and-prime-sieve.md) stays optimal when **arbitrary primes** may be used. The unique minimum-modulus phase is 157055861 modulo 223092870, and the reflected phase is 66036907 with the same minimum. This is an exact CRT set-cover certificate, not a prime occurrence.

A guard chooses one residue per prime, avoiding all marked offsets and covering all 84 interior interlopers. A prime power adds no coverage. Any prime >102 covers at most one offset because the span is 102. In a minimum we may replace these large primes by the smallest distinct primes >102, reassigning each to its same offset. Five such primes alone exceed the known feasible modulus 223092870; therefore only 103,107,109,113 need be included beyond 102. This turns the previous capped claim into a global minimum for the modulus.

At every DFS step take an uncovered offset with the fewest available guard residues for unused primes fitting the remaining product budget. Any full cover has to use one of them. The exact masks are BigInts and all products in the replay are below the exact integer limit of Number. This visits 3,086,379 states and returns the sole minimum bank. Reflection x↦−x−102 gives a bijection preserving moduli. Minimal modulus does not by itself imply minimal number of primes at larger moduli, and does not prove primality of the 19 marked entries.

```js
const run = function(H,upper){
const I=Array.from({length:H.at(-1)-1},(_,i)=>i+1).filter(x=>!H.includes(x));const primes=[];for(let n=2;n<=113;n++)if(!primes.some(p=>p*p<=n&&n%p===0))primes.push(n);
const cells=I.map((_,i)=>1n<<BigInt(i)),full=(1n<<BigInt(I.length))-1n;
const banks=[];for(let j=0;j<primes.length;j++){const p=primes[j];for(let r=0;r<p;r++)if(!H.some(h=>(h+r)%p===0)){let s=0n;I.forEach((d,i)=>{if((d+r)%p===0)s|=cells[i]});if(s)banks.push({p,r,s,b:1n<<BigInt(j)});}}
const at=cells.map(c=>banks.filter(z=>z.s&c));let best=upper+1,out=[],N=0;
function go(u,used,M,path){N++; if(!u){if(M<best){best=M;out=[];}if(M===best&&!out.some(y=>JSON.stringify(y)===JSON.stringify(path.slice().sort((a,b)=>a[0]-b[0]))))out.push(path.slice().sort((a,b)=>a[0]-b[0]));return;}
let a=null;for(let i=0;i<I.length;i++)if(u&cells[i]){const b=at[i].filter(z=>!(z.b&used)&&M*z.p<=best);if(!b.length)return;if(a===null||b.length<a.length)a=b;}
for(const z of a){if(M*z.p<=best)go(u&~z.s,used|z.b,M*z.p,[...path,[z.p,z.r]]);}
}go(full,0n,1,[]);return {best,out,N};};
const H=[0,2,6,8,18,26,32,36,42,48,56,62,68,72,78,86,92,98,102];
const z=run(H,223092870);
if(z.best!==223092870 || z.out.length!==1 ||
 String(z.out[0])!=="2,1,3,2,5,1,7,4,11,6,13,1,17,1,19,18,23,16" ||
 z.N!==3086379) throw Error(JSON.stringify(z));
```
