# Close prime-only collars: four or five reads for any safe-set size

Extend the [one-error residue aperture](https://github.com/eliottcassidy2000/math/blob/048c100f0063a97381c8cf3d4a85778de2e4b308/research/ramanujan-gilbreath-prime-residue-fault-multiplicity.md) and the [sharp two-prime modulus-12 dichotomy](https://github.com/eliottcassidy2000/math/blob/49ca3e3bcd9bf15f5b619a3ae3e91934a6a372b0/research/gilbreath-two-prime-collar-four-five-adaptive-mod12.md) to **any number of safe primes**. At odd root r the unknown x is promised only to have prime endpoint r+2x>r. Let S be the finite set of safe prime endpoints, all at least five, with largest P. Each residue query is distinct and at most one report may lie. Suppose every safe endpoint exceeds 3P/4, so the only moduli bearing any given safe p at the minimum aperture 3P are p,2p,3p; no modulus bears two safe primes.

| Safe candidates at aperture 3P | Exact adaptive reads | Exact fixed reads |
|---|---:|---:|
| One | 3 | 3 |
| At least two, all distinct modulo 12 | **4** | 3 times the number of safe primes |
| At least two, some equal modulo 12 | **5** | 3 times the number of safe primes |

The lower bound for a collision only needs the **colliding pair** to exceed 3P/4, not every safe candidate. The four-read upper bound needs only distinct mod-12 classes and uses no closeness. In particular it works for three or four distinct classes even though *neither mod 2 nor mod 3 of the half-gap can individually name them*. This is the extra case not covered by a two-prime parity decoder.

## Couple the two small tags, then verify a prime divisor

The mod-12 class of a safe endpoint is the mod-6 tag of its half-gap. First query mod 6. Let a be the safe prime with that tag, or take any default safe prime if there is none. Next query **2a and 3a**, reading both divisibility bits for a and the appropriate tag from each report.

- If both small tags agree with the first report, the mod-6 tag is correct: for each small modulus two reports agree and at most one report can be wrong. If the tag names no safe prime, reject. Otherwise take a majority of the 2a and 3a divisibility bits and a fresh query mod a.
- If a tag disagrees, the lie is spent. If both divisibility bits say yes, accept. If they disagree, the false report is one of the divisibility reports, so the first tag is truthful: verify a by mod a if its tag was named, or reject if it was not. If both say no, a cannot be the endpoint. A safe endpoint would require that the first tag was wrong, in which case the other two reports give one truthful mod-2 tag and one truthful mod-3 tag. Combine them, then verify the single candidate named by this combined tag with its own modulus. Reject if it names none or names a.

The fourth query, when used, is a prime modulus distinct from 6, 2a and 3a. The unrestricted five-read upper bound instead begins with P and 2P. If their residues reduced mod P agree, that reduced residue is correct and names at most one safe candidate; check that candidate using three fresh multiples of its prime (or stop immediately if the residue is zero, naming P). If the first two reductions disagree, use 3P to learn the truthful residue now that the lie is spent, then test the named prime once if needed.

## Why a repeated tag forces five

The three-query lower bound for a singleton and the aperture/fixed count follow from the [multiplicity proof](https://github.com/eliottcassidy2000/math/blob/048c100f0063a97381c8cf3d4a85778de2e4b308/research/ramanujan-gilbreath-prime-residue-fault-multiplicity.md): for safe a, some arbitrarily large unsafe prime matches x_a at all available moduli not bearing a. The [prime-in-progressions input](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf) applies since those moduli together are coprime to a. For two close safe choices no first query can bear both; starting with the untested safe prime and its unsafe twin leaves two lies in total and only two queries in a putative depth-three tree. Thus at least four are necessary.

Now take a close safe pair a,b with **the same half-gap mod 6**. In a putative depth-four algorithm let the first modulus be m, choosing names so a does not divide m. Report x_a mod m. The resulting second query m₂ must be a multiple of a: otherwise an unsafe twin can match the first two truthful a reports, and the last two reads cannot separate the worlds with one lie each. Reply to m₂ with x_b mod m₂. Both safe a and safe b can reach this transcript, each using at most one lie.

At the third query m₃, if a divides it, report x_b modulo m₃; otherwise report x_a modulo m₃. In the first case m₂ and m₃ agree with b, and each intersects m in a divisor of 6. In the second case m and m₃ agree with a, and each intersects m₂ in a divisor of 6. All three congruences are therefore compatible. They give a coprime endpoint class: the prime specified at each query does not divide that query's modulus. This uses that the two close primes cannot both divide a modulus and that a does not divide m. Dirichlet gives an unsafe prime answering these three queries truthfully. The safe prime used on the third reply remains live, so the unsafe prime can spend its one lie on the last reply to imitate it. This rules out depth four. It also covers any larger safe set containing this same pair, by choosing the unsafe prime beyond the whole finite safe set.

## Two exact collar checks

- At the **actual root 29**, the safe primes are **31,37,41**, with half-gaps **1,4,6**. Neither their parity nor their mod-3 classes separately are injective. Together they are, so the exact cost is **four adaptive, nine fixed** at aperture 123. The replay below tests the decoder on 1,995,640 finite cut/fault scenarios.
- The [verified consecutive-prime graft through 3557](https://github.com/eliottcassidy2000/math/blob/49ca3e3bcd9bf15f5b619a3ae3e91934a6a372b0/research/gilbreath-two-prime-collar-four-five-adaptive-mod12.md) has exactly 3559 and 3571 as safe candidates, with half-gaps 1 and 7: the colliding-tag case. The answer is five adaptive at aperture 10,713. This is a grafted wall, not a failure of Gilbreath at prime 2.

These prices apply to a prime-candidate oracle, not the problem of recognizing the next consecutive prime.

```js
const oddPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
function companions(P){
 let G=P.slice(1).map((p,j)=>(p-P[j])/2),C=[];
 while(G.length){C.unshift(G.at(-1));G=G.slice(1).map((p,j)=>Math.abs(p-G[j]));}
 return C;
}
function safePrimes(P){
 const C=companions(P),r=P.at(-1), U=1+C.reduce((a,b)=>a+b,0),Q=[];
 for(let x=1;x<=U;x++){
  let y=x;for(let j=C.length-1;j>=0;j--)y=Math.abs(y-C[j]);
  if(y<=1&&oddPrime(r+2*x))Q.push(r+2*x);
 }
 return Q;
}
function four(root,s,read){
 const named=Array(6).fill(0);for(let p of s)named[((p-root)/2)%6]=p;
 const t=read(6),a=named[t]||s[0], b=read(2*a), c=read(3*a);
 const hit=v=>(root+2*v)%a===0;
 if(t%2===b%2&&t%3===c%3){
  if(!named[t])return false;
  return Number(hit(b))+Number(hit(c))+Number(hit(read(a)))>=2;
 }
 if(hit(b)&&hit(c))return true;
 if(hit(b)!==hit(c))return Boolean(named[t])&&hit(read(a));
 const tt=[0,1,2,3,4,5].find(j=>j%2===b%2&&j%3===c%3),p=named[tt];
 return p!==0&&p!==a&&(root+2*read(p))%p===0;
}
const P=[3,5,7,11,13,17,19,23,29],Q=[3527,3529,3533,3539,3541,3547,3557];
if(safePrimes(P).join()!=="31,37,41"||safePrimes(Q).join()!=="3559,3571")throw Error("collar");
let cases=0;
for(let x=1;x<50000;x++){
 if(!oddPrime(29+2*x))continue;
 const S=[31,37,41],Y=S.includes(29+2*x);
 let path=[];
 const base=four(29,S,q=>(path.push(q),x%q));
 if(base!==Y||new Set(path).size!==path.length||path.some(q=>q>123))throw Error("truth");
 for(let loc=0;loc<path.length;loc++)for(let r=0;r<path[loc];r++){
  let now=[],out=four(29,S,q=>{now.push(q);return now.length===loc+1?r:x%q;});
  if(out!==Y||new Set(now).size!==now.length||now.length>4||now.some(q=>q>123))throw Error("fault");
  cases++;
 }
}
if(cases!==1995640)throw Error('census');
```

## Both branches with four safe primes on genuine rooted data

The same finite collar replay gives two adjacent rooted examples. Through root **31**, the safe set is **37,41,43,47**: all four possible prime classes modulo 12 occur. The aperture is **141** and the exact costs are four adaptive or twelve fixed. Through root **37**, the safe set is **41,43,47,53**. The primes 41 and 53 share a class; both are above three quarters of 53. At the minimum aperture **159** the exact costs are five adaptive or twelve fixed. These give an actual rooted transition between four and five with the same number of safe candidates.

Using the replay's prime prefix P through 29, the two additional certificates are:

```js
if(safePrimes([...P,31]).join()!=="37,41,43,47")throw Error("root 31");
if(safePrimes([...P,31,37]).join()!=="41,43,47,53")throw Error("root 37");
```
