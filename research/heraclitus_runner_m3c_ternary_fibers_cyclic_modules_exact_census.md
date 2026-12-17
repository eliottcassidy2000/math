# The ternary M3c tournament fibers have intrinsic cyclic shores

The [unit-tournament alias classification](https://github.com/eliottcassidy2000/math/blob/bd643f07b89ccc3c3a9dba1d7af386ba25026a90/research/runner-m3c-simplex-integral-lift-and-modular-rotation-fibers.md) and [one-score repair](https://github.com/eliottcassidy2000/math/blob/f38f833553eed0c7a75df74acf3ae05237669c35/research/m3c-runner-one-score-and-ternary-tournament-fibers.md) describe which changes preserve the named triangle curls and runner scores modulo 3. Here we identify the unique cyclic shoring in the strong case and count the labelled read fibers by size, without enumerating the tournaments.

## Strong case: exact two-member fibers

In a tournament made by directing three nonempty shores cyclically, every proper module lies in one shore. Indeed a module meeting exactly two shores is seen with opposite directions by a vertex of the third. If it meets all three, an outside vertex sees two other shores with opposite directions. Conversely the three shores themselves are modules, so they are the **unique maximal proper modules**. Reversing the cyclic direction therefore gives exactly one other tournament in the read fiber, not one for each possible partition. Uniform directed cuts cannot occur in such a strong tournament.

For exact runner row sums, the three shores must all have the same size m. At n=3m the strong two-member fibers are counted by
```
(3m)! / (6(m!)^3) · 2^(3 binom(m,2)).
```
Choose the unordered partition and three arbitrary internal tournaments; the two cyclic directions are its fiber, not a factor of two in the class count. For scores only modulo 3, replace equal sizes with positive sizes a,b,c of the same residue mod 3. The analogous count S_n is one sixth of the sum of n!·2^(binom(a,2)+binom(b,2)+binom(c,2))/(a!b!c!) over those ordered triples of sum n. When 3 does not divide n, neither a three-shore alias nor a two-shore cut preserving the scores is possible.

## Reducible case: cyclic component census

For n divisible by 3, write a reducible tournament as an ordered list of its strongly connected components. Uniform cuts are exactly the gaps of this list. In a fixed cyclic list with m≥2 components, root choices give m labelled tournaments. Root choices with the same prefix size modulo 3 constitute one read fiber. If t_r is the number of cuts with residue r, there is one fiber of size t_r for every nonzero t_r. Changing the provisional root merely permutes these counts.

Let c_i count the strongly connected tournaments on i specified labels. Compute c_n by subtracting Σ_(i<n) binom(n,i)c_i 2^binom(n−i,2) from 2^binom(n,2), using the first strong component. For each ordered composition (s_1,…,s_m) of n into component sizes, give it weight n!·∏c_(s_i)/s_i!. Multiply by the number of residues r with t_r=k. Summing and dividing by m counts the reducible size-k fibers because each cyclic list has exactly m roots. Add S_n strong double fibers and c_n−2S_n strong singletons.

| n | Singleton fibers | Two-member fibers | Three-member fibers | Four-member fibers |
|---:|---:|---:|---:|---:|
| 3 | 6 | 1 | 0 | 0 |
| 6 | 29,328 | 1,720 | 0 | 0 |
| 9 | 68,519,337,984 | 99,639,296 | 286,720 | 0 |
| 12 | 73,782,084,859,098,562,560 | 2,445,661,250,650,112 | 37,241,487,360 | 378,470,400 |

At n=6, the 1,720 doubles split into 640 cut-rotation fibers and 1,080 strong cyclic reversals. Exact scores retain 120 strong doubles and eliminate all 640 cut rotations. For n divisible by 3 the largest fiber has size max(2,n/3): the strong bound is two, and a transitive tournament attains n/3. These are labelled unit tournaments, not weighted charts or rectangle layouts.

## Exact integer replay

```js

const fact=[1n];for(let i=1;i<=12;i++)fact[i]=fact[i-1]*BigInt(i);
const bin=(n,k)=>fact[n]/(fact[k]*fact[n-k]);
const all=n=>1n<<BigInt(n*(n-1)/2);
const C=[0n];for(let n=1;n<=12;n++){
 let z=all(n);for(let i=1;i<n;i++)z-=bin(n,i)*C[i]*all(n-i);C[n]=z;
}
function census(n){
 let strong=0n,exact=0n;
 for(let a=1;a<n-1;a++)for(let b=1;b<n-a;b++){
  const c=n-a-b;if(a%3!==b%3||a%3!==c%3)continue;
  const w=fact[n]*all(a)*all(b)*all(c)/(fact[a]*fact[b]*fact[c]);
  strong+=w;if(a===b&&b===c)exact+=w;
 }
 if(strong%6n||exact%6n)throw Error("shore quotient");strong/=6n;exact/=6n;
 const out={};
 for(let m=2;m<=n;m++){
  const by={};
  function walk(parts,rem,w){
   const j=parts.length;
   if(j===m){
    if(rem)return;let t=0,f=[0,0,0];
    for(const h of parts){f[t%3]++;t+=h;}
    for(const s of f)if(s)by[s]=(by[s]??0n)+w;
    return;
   }
   for(let i=1;i<=rem-(m-j-1);i++)if(C[i])walk([...parts,i],rem-i,w*bin(rem,i)*C[i]);
  }
  walk([],n,1n);
  for(const [s,w] of Object.entries(by)){
   if(w%BigInt(m))throw Error("rotation quotient");out[s]=(out[s]??0n)+w/BigInt(m);
  }
 }
 out[1]=(out[1]??0n)+C[n]-2n*strong;
 out[2]=(out[2]??0n)+strong;
 if(Object.entries(out).reduce((z,[k,v])=>z+BigInt(k)*v,0n)!==all(n))throw Error("census");
 return [Object.values(out).map(String).join(),String(strong),String(exact)];
}
if(census(6).join("|")!=="29328,1720|1080|120"||
   census(9).join("|")!=="68519337984,99639296,286720|78479360|143360")throw Error("replay");

```
