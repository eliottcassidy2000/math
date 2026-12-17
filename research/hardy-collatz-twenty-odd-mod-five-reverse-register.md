# The twenty-odd chord's mod-5 bit in the reverse register

[Littlewood's one-step veto](https://github.com/eliottcassidy2000/math/blob/35ea78e5d14c89c2e6a0a9fa2e4f42aab1936d76/research/littlewood-collatz-twenty-odd-penultimate-parent-sharp-five-adic-veto.md) gives u=1 mod 5 at v=(3^20 u−1)/4, with n=2^20 u−1. Keep u=1 mod 20 and u>0, enlarging the chord family by not requiring either a square chord or a specified Pell ray. For inverse shortcut letters E:x↦2x and O:x↦(2x−1)/3 (only if integral), use E:r↦2r and O:r↦3−r mod 5 from state 0. Both are permutations, so a *named* word never loses the residue information. But the veto itself does not persist: O gives 3, OE gives 1, and both legal fresh length-three words OEE and OEO give 2. Fresh means the first inverse edge is O rather than retracing the previous halving.

For smaller sources already passing mod 8, **25 is the first length where 5 removes an additional word** in this enlarged register. The word O E O^21 E E needs 9|u and ends at 2^23 u/9−4, smaller than n, 4 mod 8 and 3 mod 5. Through length 19 there is no smaller fresh word. At lengths 25 and 29, mod 5 cuts the smaller mod-8 screen from 3 to 2 and from 24 to 14, respectively. The known length-29 double-square join is unaffected. These are counts of words in a local register, not densities, actual square witnesses, or a result for all landings. The [near-wall ternary register](https://github.com/eliottcassidy2000/math/blob/38a5b74b98e9281992438ff6e67fcbea327f3eb2/research/collatz-fermat-mersenne-quadratic-read-and-minimal-near-wall-register.md) can carry this mod-5 phase as a separate state without changing ternary legality.

The exact affine replay writes u=20(r+qt)+1 with t≥0 and incumbent a t+b. A ternary restriction chooses one t=3z+j if the current coefficient is a unit mod 3. A negative relative slope, or equal slope with negative intercept, intersects all congruence classes of a square-residue test at arbitrarily late parameters. The replay also verifies there are no positive-relative-slope exceptions at small t.

```js
const N=3n**20n,A=20n*2n**20n,B=2n**20n-1n;
const mod=(a,m)=>(a%m+m)%m;
function square(a,b,p){
 const s=new Set;for(let j=0n;j<p;j++)s.add(j*j%p);
 for(let j=0n;j<p;j++)if(s.has(mod(a*j+b,p)))return true;
 return false;
}
let rows=[["O",10n*N/3n,(N/3n-1n)/2n,1n,0n]], seen=[];
for(let l=1;l<=29;l++){
 const S=rows.filter(([w,a,b,q,r])=>{
  if(a>A*q&&b<A*r+B)throw Error("small exceptional intercept");
  return a<A*q || a===A*q&&b<A*r+B;
 });
 const Q=S.filter(([,a,b])=>square(a,b,8n));
 const R=Q.filter(([,a,b])=>square(a,b,40n));
 if(l<=19&&S.length)throw Error("premature descent");
 if(l===25&&Q.find(x=>!R.includes(x))?.[0]!=="OE"+"O".repeat(21)+"EE")
   throw Error("first joint veto");
 if(l>=20)seen.push([S.length,Q.length,R.length]);
 rows=rows.flatMap(([w,a,b,q,r])=>{
  const out=[[w+"E",2n*a,2n*b,q,r]];
  if(a%3n===0n){if((2n*b-1n)%3n===0n)out.push([w+"O",2n*a/3n,(2n*b-1n)/3n,q,r]);}
  else for(let j=0n;j<3n;j++)if((2n*(a*j+b)-1n)%3n===0n)
   out.push([w+"O",2n*a,(2n*(a*j+b)-1n)/3n,3n*q,r+q*j]);
  return out;
 });
}
if(JSON.stringify(seen)!=="[[1,0,0],[1,0,0],[2,0,0],[3,1,1],[4,1,1],[12,3,2],[17,4,4],[23,5,4],[70,18,14],[100,24,14]]")
 throw Error("census");
```
