# Cheap supports along 300 unbounded Carmichael starter rays

December 10, 2026. The [31-starter boundary scan](https://github.com/eliottcassidy2000/math/commit/f04692454d3d8a3eb94c1990b08c9faa41412658) used $1\le c\le5$. This scan moves to $8\le c\le32$ and the $a=15$ section suggested by the [globally exposed two-starter examples](https://github.com/eliottcassidy2000/math/commit/bb3c6340de8351995a9df1e84054047da811972c). Rather than count all grade-three supports, it looks for witnesses that propagate along an unbounded exponent ray.

For $D=3^a7^bQ^c$, take $Q$ from the table and $(b,c)\in\{15,19,27\}\times\{8,\ldots,32\}$. The proposed support $\{3,7,Q\}$ is feasible with grade three at $a=15$, since $Q-1=2\cdot 3^u7^v$ with $u\le5$, $v\le1$. But **none of the 375 rails at $a=15$ minimizes at grade three**. Moreover 300 admit grade at most two on a certified unbounded ray in $a$.

| Q | Grade 1 at a=15 | Grade 2 at a=15 | Propagating witness with i≤15 | Propagating witness with i≤100 | Largest first i among those certified |
|---:|---:|---:|---:|---:|---:|
| 43  | 2 | 73 | 26 | 64 | 86 |
| 127 | 2 | 73 | 24 | 65 | 91 |
| 163 | 2 | 73 | 23 | 62 | 84 |
| 379 | 2 | 73 | 17 | 54 | 97 |
| 487 | 1 | 74 | 21 | 55 | 96 |

## Witness propagation

If $p=2\cdot3^i7^bQ^c+1$ is prime, then for every $a\ge i$ the integer $3^{a-i+1}p$ has totient $4D$. This is a grade-two witness, not just a grade-three tie; the original triple is not minimizing wherever it is feasible. Thus all 300 certified rays have grade at most two for every $a\ge97$. The other 75 rays have not been ruled out by this ray test, which only searches $i\le100$. Their fixed-$a$ cheap supports may not contain 3 and cannot simply be propagated.

At fixed $a=15$, one enumerates $p-1=2^w3^i7^jQ^k$ with $w\le2$ and the row bounds for the entire table. There can only be one selected prime of grade 1 or 2, or two distinct primes of grade 1. Fit means the sum of demands is at most the target row in every coordinate, and equality is needed in each row whose own prime is not selected. This includes all possible cheap supports and classifies the minima in that finite section. For every used prime the replay certifies primality from the complete factorization of $p-1$. Rejected candidates have a small divisor or an actual strong compositeness witness; merely passing a probable-prime test does not accept them.

## Scope and archive transfers

This does not settle uniqueness at grade 1 or 2, nor arbitrary exponents or starters, and is not a proof of [Carmichael's conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient). The activated CRT clique discussion suggested retaining the actual supporting prime instead of conflating cheap counts with transportable witnesses. Equal-character descent and the marked totient laws give further reasons to retain joint arithmetic labels. Their conclusions do not transfer directly. The Mellin-edge density uses a comparable distinction between typical occurrence and worst phase, but gives no bound in this sieve.

- [Quadratic splitting in the 3- and 7-worlds](https://github.com/eliottcassidy2000/math/commit/8660471c8b0dad9c9d253c8b64f2eaf289560827): keep the 3 and 7 rows separately, rather than comparing a scalar odd part.
- [The $H$ versus lambda fibre audit](https://github.com/eliottcassidy2000/math/commit/9841a5a4ae5037f57b14d517622e930e4f5da3e4): the count as an observable cannot substitute for the label indicating whether a witness retains 3.
- [The free-patch bridge lattice](https://github.com/eliottcassidy2000/math/commit/d885a072a43ad221558546a2bbfc0bfcbec3cd78): a finite structured patch is a useful probe only if the argument says which direction can be continued beyond it.

## Exact JavaScript replay

```js
function pow(a,e,n){
 let x=1n;
 while(e){if(e&1n)x=x*a%n; a=a*a%n; e>>=1n;}
 return x;
}
function composite(n){
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])
  if(n%p===0n)return n!==p;
 let d=n-1n,s=0;while(d%2n===0n){d/=2n;s++;}
 for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
  a%=n;if(!a)continue;
  let x=pow(a,d,n);if(x===1n||x===n-1n)continue;
  for(let i=1;i<s&&x!==n-1n;i++)x=x*x%n;
  if(x!==n-1n)return true;
 }
 return false; // not certified composite; no primality claim
}
function gcd(a,b){a=a<0n?-a:a;while(b){const r=a%b;a=b;b=r;}return a;}
function cert(n,F){
 if(composite(n))return false;
 for(const p of F)if(![2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n].some(a=>pow(a,n-1n,n)===1n&&gcd(pow(a,(n-1n)/p,n)-1n,n)===1n))
  throw Error("prime not certified "+n);
 return true;
}



function ray(Q,bs,cs,max){
 const out=[];
 for(const b of bs)for(const c of cs){const d=7n**BigInt(b)*Q**BigInt(c);let i=0;
  for(;i<=max;i++){const p=2n*3n**BigInt(i)*d+1n;if(cert(p,[2n,7n,Q,...(i?[3n]:[])]))break;}
  out.push([b,c,i]);
 } return out;
}
function fixedA(Q) {
 const A=15,B=27,C=32, one=[], two=[];
 for(let w=1;w<=2;w++)for(let a=0;a<=A;a++)for(let b=0;b<=B;b++)for(let c=0;c<=C;c++){
  const p=(1n<<BigInt(w))*3n**BigInt(a)*7n**BigInt(b)*Q**BigInt(c)+1n;
  if(cert(p,[2n,...(a?[3n]:[]),...(b?[7n]:[]),...(c?[Q]:[])]))
   (w===1?one:two).push([a,b,c,p===3n?1:p===7n?2:p===Q?4:0]);
 }
 let count=[0,0,0];
 for(const b of [15,19,27])for(let c=8;c<=32;c++){
  function fits(x,y,z,m){return x<=A&&y<=b&&z<=c&&(x===A||m&1)&&(y===b||m&2)&&(z===c||m&4);}
  if(one.some(p=>fits(...p))){count[1]++;continue;}
  if(two.some(p=>fits(...p))){count[2]++;continue;}
  let ok=false;
  find:for(let i=0;i<one.length;i++)for(let j=i+1;j<one.length;j++){
   const p=one[i],r=one[j];
   if(fits(p[0]+r[0],p[1]+r[1],p[2]+r[2],p[3]|r[3])){ok=true;break find;}
  }
  if(!ok)throw Error("no cheap support: "+[Q,b,c]);
  count[2]++;
 }
 return count.slice(1);
}
const data=[[43n,1,1],[127n,2,1],[163n,4,0],[379n,3,1],[487n,5,0]];
const expected=[[2,73,26,64,86],[2,73,24,65,91],[2,73,23,62,84],[2,73,17,54,97],[1,74,21,55,96]];
for(let i=0;i<data.length;i++){
 const [Q,u,v]=data[i];
 if(Q!==2n*3n**BigInt(u)*7n**BigInt(v)+1n || !cert(Q,[2n,3n,...(v?[7n]:[])]))throw Error("starter");
 const r=ray(Q,[15,19,27],Array.from({length:25},(_,j)=>j+8),100);
 const a=[...fixedA(Q),r.filter(x=>x[2]<=15).length,r.filter(x=>x[2]<=100).length,Math.max(...r.filter(x=>x[2]<=100).map(x=>x[2]))];
 if(a.join()!==expected[i].join())throw Error("bad census "+[Q,...a]);
}
```
