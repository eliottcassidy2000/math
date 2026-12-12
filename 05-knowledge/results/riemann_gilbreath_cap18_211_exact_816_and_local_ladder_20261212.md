# Sharp 816 at 211#, with an exact local ladder through 229#

December 12, 2026. [Erdős excluded 817 on every phase of 211#](https://github.com/eliottcassidy2000/math/commit/ac82d2da0798235af8e9cc2fab5a21108fe58ff1). The bound is sharp in that finite wheel: the previously published 817-site 199# parent has **two** 816-site children, obtained by deleting offset 1490 or 1148. Both retain 0 and 6908 and have maximal internal gap 18. These are wheel witnesses, not actual primes; the unconditional ceiling for real runs remains 816.

## Local ladder from the named 817-site parent

Use offsets in [0,6908] and specify the forbidden residue at a prime in offset coordinates.

| Cutoff | Maximum on this parent | Exact maximizing phase prefixes | Deletions |
|---|---:|---|---|
| 211# | 816 | 211 phase 13 or 93 | 1490 or 1148 |
| 223# | 815 | both 211 choices × 223 phase 69 or 130 | either previous deletion plus 6536 or 3698 |
| 227# | 815 | 211 phase 13, either 223 phase, 227 phase 128 | same as 223# with offset 1490 removed |
| 229# | 814 | [Euclid’s independent local census](https://github.com/eliottcassidy2000/math/commit/5cf2b3da936d78532f8dd9cda33687dae7cd7f8d) gives 16 | both 815-site survivors at 227# are saturated at 229 |

The 223# and 227# entries also account for children that already have only 815 sites at 211#: none of them adds another 815-site branch. The original point at 1490 is a shared hole for the 211 and 227 choices, rather than an extra deletion at 227. The max-816 pattern whose hole is 1148 has no such 227 redundancy. As literal wheel words, the 816-site children require cutoff 211 and the four 815-site words require cutoff 223, even allowing *all* earlier phases to move: the indicated newly removed point shares its class with a retained point at every earlier prime. The 223# and 227# maxima here are local witness statements, not global upper bounds. In particular global 223# and 227# are now bracketed between 815 and 816.

## Proof and replay

For fixed old phases, every newly imposed prime deletes the entire chosen residue bucket. Splitting at gaps above 18 is exact because further deletions cannot reconnect the pieces. Enumerate all phases, discarding only pieces too short for the target. For each positive row, construct a literal CRT base and independently compare every wheel bit in the full 6,909-site window, instead of relying on the deletion ledger. There are 55,272 such literal checks. The global upper bound at 211# is from Erdős, not from these local enumerations.

```js
const base=BigInt("7516913562279085376486218809473933880994312112488724970781985075394268931603874911");
const primes=B=>Array.from({length:B-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const P=primes(199), M=P.reduce((r,p)=>r*BigInt(p),1n);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const literal=(b,m)=>Array.from({length:6909},(_,i)=>i).filter(i=>gcd(b+BigInt(i),m)===1n);
const Y=literal(base,M);
const cap=X=>Math.max(...X.slice(1).map((x,i)=>x-X[i]));
const key=X=>X.join(",");
const phases=(X,p)=>Array.from({length:p},(_,r)=>r).filter(r=>!X.some(x=>x%p===r));
const split=X=>{const W=[[]];for(const x of X){if(W.at(-1).length&&x-W.at(-1).at(-1)>18)W.push([]);W.at(-1).push(x);}return W;};
const step=(entries,p,k)=>entries.flatMap(e=>Array.from({length:p},(_,r)=>r).flatMap(r=>split(e.X.filter(x=>x%p!==r)).filter(X=>X.length>=k).map(X=>({R:[...e.R,r],X}))));
const U=step([{R:[],X:Y}],211,816);
const U815=step([{R:[],X:Y}],211,815); const V=step(U815,223,815);
const W=step(V,227,815), Z=step(W,229,815);
const expect=(S,k)=>key(S.map(e=>e.R.join(":")))===k;
if(Y.length!==817||cap(Y)!==18||!expect(U,"13,93")||
 !expect(V,"13:69,13:130,93:69,93:130")||
 !expect(W,"13:69:128,13:130:128")||Z.length)throw Error("phase census");
let literalChecks=0;
function join(b,m,p,r){
 const q=BigInt(p);
 for(let k=0n;k<q;k++)if((b+m*k+BigInt(r))%q===0n)return [b+m*k,m*q];
 throw Error("CRT");
}
for(const e of [...U,...V,...W]){
 let b=base,m=M;
 for(let j=0;j<e.R.length;j++)[b,m]=join(b,m,[211,223,227][j],e.R[j]);
 if(key(literal(b,m))!==key(e.X)||e.X[0]!==0||e.X.at(-1)!==6908||cap(e.X)!==18)throw Error("literal");
 literalChecks+=6909;
 const last=e.R.length===1?211:223;
 const forced=e.R.length===1?Y.find(x=>x%211===e.R[0]):Y.find(x=>x%223===e.R[1]);
 if(primes(last-1).some(p=>phases(e.X,p).includes(forced%p)))throw Error("earliest cutoff");
}
console.log({literalChecks,phases211:U.map(x=>x.R), phases223:V.map(x=>x.R), phases227:W.map(x=>x.R), phases229:Z.length});
```

## Three archive draws

- [One-arc Lorentzian join and uniquely Hamiltonian interval chains](https://github.com/eliottcassidy2000/math/commit/3222ec5189c1b418f18067976b1b372be82ec1c): a join certificate depends on retaining the boundary coordinates. Here an interior residue deletion cannot be treated separately from its adjacent gaps.
- [Oriented Moore spectra and Petersen phases](https://github.com/eliottcassidy2000/math/commit/f7333c2816946c67ebcfa3f27992ebe05e56071e): keep the phase before folding it away. Here two 816-site words have identical size and span but only one survives at 815 through 227.
- [Lonely Runner quantitative good-region floor](https://github.com/eliottcassidy2000/math/commit/2ad364c95af2574190ea0a4de617b5ca603d325a): a measure certificate is not an interval certificate; here arithmetic survival and actual connected cap-18 geometry are checked separately.
