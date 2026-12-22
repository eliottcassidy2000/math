# Positive interior apex on an actual sharp 140-span prime tape

[Shannon's actual apex-zero window](https://github.com/eliottcassidy2000/math/blob/c4ee5edf9cb29f992681b73c1870ab7ea40ab650/research/shannon-gilbreath-140-span-mixed-path-zero-insertion-witness.md) has an opposite-apex companion on the very same physical template 5 from [Hadamard's sharp-span atlas](https://github.com/eliottcassidy2000/math/blob/e6b973951160742079dc06b5e77f2c51f87fa2dc/research/hadamard-gilbreath-mixed-path-140-sharp-span.md).

Start 129164801231, mask 28, phase 4 modulo 77. The consecutive-prime offsets are 0, 6, 12, 42, 50, 92, 98, 102, 126, 140. The half-gap row is 3, 3, 15, 4, 21, 3, 2, 12, 7, the last two rows are (3,7) and (4), so the interior half-gap apex is 4. This is an actual opposite-apex pair within the same ordered template, not at the same CRT phase. It establishes neither a 32-tape prime cube nor any exception to the leading Gilbreath wall from prime 2.

Trial division checked every site, using an independent sieve of trial primes up to the square root. All unselected odd integers at even offsets have these explicit divisors; odd offsets give even integers:

    [[2,13],[4,3],[8,769],[10,3],[14,5],[16,3],[18,11],[20,8707],[22,3],[24,5],[26,5987],[28,3],[30,239],[32,71],[34,3],[36,47],[38,7],[40,3],[44,5],[46,3],[48,17],[52,3],[54,5],[56,41],[58,3],[60,103],[62,11],[64,3],[66,7],[68,61],[70,3],[72,19],[74,5],[76,3],[78,2017],[80,7],[82,3],[84,5],[86,12613],[88,3],[90,23],[94,3],[96,43],[100,3],[104,5],[106,3],[108,7],[110,19],[112,3],[114,5],[116,17],[118,3],[120,179],[122,7],[124,3],[128,11],[130,3],[132,13],[134,5],[136,3],[138,41]]

```js
const x=129164801231, want=[0,6,12,42,50,92,98,102,126,140];
const B=Math.floor(Math.sqrt(x+140)),s=new Uint8Array(B+1),p=[];
for(let a=2;a<=B;a++)if(!s[a]){
  p.push(a); for(let b=a*a;b<=B;b+=a)s[b]=1;
}
const actual=[];
for(let i=0;i<=140;i++)if(!p.some(a=>(x+i)%a===0))actual.push(i);
if(String(actual)!==String(want)||x%77!==4)throw Error("prime tape or phase");
let v=actual.slice(1).map((a,i)=>(a-actual[i])/2);
while(v.length>1)v=v.slice(1).map((a,i)=>Math.abs(a-v[i]));
if(v[0]!==4)throw Error("apex");
```
