# The cap-six crown guard ceiling stays 29 under fully additive phases

[Littlewood’s 99-form construction](https://github.com/eliottcassidy2000/math/blob/f93766a878982b3de7ef72c0b3a600a8571c3e87/research/littlewood-gilbreath-crown-admissible-99-tuple-shore-guards.md) reaches ceiling 29 with four extra guard primes, using each prime on only one shore. Its lower bound through 23 covered only that model. Allow each prime to depend on **both** shores through an arbitrary additive table (r_{ij}=a_i+b_j) modulo that prime. Keep the old wheel fixed at 271 modulo 2310. The sharp ceiling is still 29: through 23 exactly 43 of the 45 labeled unwanted sites can be covered, versus 42 with shore separation. Independent nonadditive corner phases can cover all 45 through 23.

Fix a guard prime p. Gauge (a_0=0), then enumerate (a_1,a_2). In each column j the legal (b_j) are the intersection of three translates of the safe phase sets. These choices are independent across columns; their union masks are therefore the exact set of attainable coverage masks. Primes 19 and 23 each cover at most 9 sites; the joint union of 13 and 17 covers at most 27. Thus any 44-site solution would use a first-pair mask of size at least 26, and both last masks must cover at least 8. Checking just those combinations yields maximum 43. Attainment at 29 is the published shore-separable witness, a special case of additive phases; the original four-prime lower bound remains valid even with no phase restriction. This obstruction is about the fixed wheel and fixed prime divisors of skipped sites, not actual primality or different phase charts.

## Exact replay

```js
const A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]];
const B=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const T=A.flatMap(a=>B.map(b=>[...new Set([...a,...b])]));
const H=T.map(t=>Array.from({length:40},(_,i)=>2*i)
  .filter(o=>!t.includes(o)&&[3,5,7,11].every(p=>(271+o)%p)));
const P=[13,17,19,23], pop=x=>x.toString(2).replaceAll("0","").length;
const mask=(k,p,r)=>H[k].reduce((s,o,j)=>(r+o)%p?s:s|(1n<<BigInt(5*k+j)),0n);
const safe=(k,p,r)=>T[k].every(o=>(o+r)%p);
function masks(p){
  const R=Array.from({length:p},(_,r)=>r), D=new Set();
  const V=T.map((_,k)=>R.map(r=>safe(k,p,r)?mask(k,p,r):null));
  for(const a of R)for(const b of R){
    const C=[0,1,2].map(j=>R.flatMap(r=>{
      const t=[V[j][r],V[j+3][(r+a)%p],V[j+6][(r+b)%p]];
      return t.includes(null)?[]:[t[0]|t[1]|t[2]];
    }));
    for(const x of new Set(C[0]))for(const y of new Set(C[1]))
      for(const z of new Set(C[2]))D.add(x|y|z);
  }
  return [...D].map(m=>[m,pop(m)]);
}
const [A13,A17,A19,A23]=P.map(masks), AB=new Set();
let max12=0;
for(const [a] of A13)for(const [b] of A17){
  const x=a|b,n=pop(x);max12=Math.max(max12,n);
  if(n>=26)AB.add(x);
}
if(max12!==27||[A19,A23].some(D=>D.some(([,n])=>n>9)))throw Error("caps");
let best=0;
for(const a of AB)for(const [c,i] of A19.filter(([,n])=>n>=8))
  for(const [d,j] of A23.filter(([,n])=>n>=8))
    best=Math.max(best,pop(a|c|d));
if(best!==43)throw Error("additive maximum");
const free=[[1,9,1,6],[2,5,1,10],[1,9,1,10],[4,9,7,6],[2,5,2,1],
            [1,9,2,1],[1,9,9,6],[2,5,2,13],[3,9,7,0]];
free.forEach((r,k)=>{
  // Last prime is not needed on corner 8; choose any safe residue there.
  if(k===8)r[3]=Array.from({length:23},(_,i)=>i).find(i=>safe(k,23,i));
  if(!P.every((p,j)=>safe(k,p,r[j]))||pop(P.reduce((s,p,j)=>s|mask(k,p,r[j]),0n))!==5)
    throw Error("free witness");
});
```

For prime-tape context see [Nemenyi’s exact accepted corner and the extra-prime near-match](https://github.com/eliottcassidy2000/math/blob/fd3f84ea3240c9d50fc948160839e109b9be0b93/research/nemenyi-gilbreath-cap-six-hexagon-actual-prime-corner.md). This guard bound gives neither additional actual-prime corners nor a Gilbreath bound.
