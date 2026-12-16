# The delayed 523 clock reads the first square digit at 29

Continue [the delayed 7-adic digit and the 29-adic fold](https://github.com/eliottcassidy2000/math/blob/37aa7112881040c3f69799b486976d8fb48bc7fb/research/collatz-pell-delayed-seven-digit-and-quadratic-29-fold.md) for the fixed pair of genuine length-32 Collatz square joins. There is a second delayed prime, **523**, but its geometry differs from 7: on every accepted phase both Pell coordinates are units, so every 523 cell is linear after the early return. The phase is enough to read the first square digit of the critical 29-fold.

Use u+v√6=(1+√6)U^e, U=5+2√6 and B=(8Jv²+K)/P from the [logarithmic census](https://github.com/eliottcassidy2000/math/blob/98f8f343610795f6fe5de3d2393cfebdbd0898ee/research/collatz-sharp32-pell-join-exact-logarithmic-count.md). Then ord_523(U)=174=6·29, and U^174=(1,44585227) in the coefficient pair modulo 523³. The second entry is 523²·163. In the two allowed branches e≡1,4 mod 6, each 29-element phase set yields the **same 29 distinct B residues** modulo 523. Both coordinates stay nonzero. At each fixed phase there is a single B residue mod 523², and every higher 523-adic digit is free. These are exact statements for each k≥7.

## The new dependency

Now select the critical phase B≡33 mod 41 of the 29-fold. The even branch has e≡12 mod 28, r=v/29; the odd branch has e≡5 mod 28, r=u/29. The normalized square digit in either branch is r² mod 29. Within each branch the 29 addresses at 523 determine e mod 29, and together with the specified phase mod 28 this determines r mod 29. It follows that this fine 29 digit is **not independent** of the first 523 digit:

* Out of the 29 possible 523 residues, B≡122 is the unique one giving a zero normalized square digit, in *both* branches.
* Each nonzero square digit has exactly two 523 addresses. Thus rather than 29×15 cells there are just 29 allowed joint cells per branch, all with the same logarithmic leading weight conditional on that branch and the critical phase.

No primes were imposed on the Collatz orbit. These counts concern actual first-meeting seeds of the two fixed tapes.

## Proof and short replay

The active exponent classes on any fixed rung have period T_k with gcd(T_k,174)=6 and gcd(T_k,28)=4. Specifying the critical phase selects one of the seven lifts in each class mod 28. Adding 7T_k then ranges freely over e mod 29. For a given residue mod 523 we can therefore impose any higher 523 digit: the increment 29·7T_k is a multiple of 174, is prime to 523, and has coefficient valuation 2 in its unit return. In the square read, the derivative is a unit times uv, nonzero at 523. Binomial expansion then gives one free 523 digit for each additional power of 523 in the exponent. This works simultaneously with the prescribed 29 digit, which only uses e mod 29·28. The codomain is a graph over the 523 address, not a Cartesian product.

```js
const P=14755320499n,J=3486784401n,K=92064214136n;
const mod=(x,m)=>(x%m+m)%m;
function pw(e,m){
 let a=1n,b=0n,x=5n,y=2n;
 for(;e;e>>=1n){
  if(e&1n)[a,b]=[mod(a*x+6n*b*y,m),mod(a*y+b*x,m)];
  [x,y]=[mod(x*x+6n*y*y,m),mod(2n*x*y,m)];
 }
 return [a,b];
}
function state(e,m){let [a,b]=pw(e,m);return [mod(a+6n*b,m),mod(a+b,m)];}
const q=523n, M=q**3n, ok=(c)=>{if(!c)throw Error("certificate");};
ok(pw(174n,M).join()==="1,44585227");
for(const d of [2n,3n,29n])ok(pw(174n/d,q).join()!=="1,0");
let inv=1n;while(mod(P*inv,q)!==1n)inv++;
let sets=[];
for(const [s,t,idx] of [[4n,12n,1],[1n,5n,0]]){
 let A=new Map;
 for(let j=0n;j<29n;j++){
  const e=t+28n*j, f=Array.from({length:29},(_,l)=>s+6n*BigInt(l)).find(l=>l%29n===e%29n);
  const [u,v]=state(f,q), w=state(e,29n**2n)[idx];
  ok(u!==0n&&v!==0n&&w%29n===0n);
  const b=mod((8n*J*v*v+K)*inv,q), r=w/29n;
  ok(!A.has(b)); A.set(b,r*r%29n);
 }
 ok(A.size===29&&A.get(122n)===0n);
 for(let r of new Set(A.values()))ok([...A.values()].filter(x=>x===r).length===(r===0n?1:2));
 sets.push([...A.keys()].sort((a,b)=>a<b?-1:1).join());
}
ok(sets[0]===sets[1]);
```
