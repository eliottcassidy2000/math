# Prime closure of the 80 gap-16 depth-99 witnesses

Use the exact [80-word height-five witness bank](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4). Each pattern has 101 marked odd sites across span 946. Ask what the marked primes already force about the 373 unmarked odd sites, even without assuming that they form a consecutive block.

**Exact residue result.** In 24 words exactly 323 skipped sites are individually forced composite; in the other 56 exactly 321 are. Each of the remaining 50 or 52 sites can be added *individually* without breaking admissibility. Jointly, however, an admissible extension can add at most **46** sites: 40 words have maximum 46 and 40 have maximum 45. For prime starts greater than 153 this yields a deterministic cap of 147 primes in the full span for any marked occurrence of a witness, independently of whether the original pattern is consecutive.

Under Dickson's conjecture these maxima are sharp as *prime populations*: for each word, every number of extra primes from zero to its stated maximum is achieved by an admissible extension with all other skipped sites forced composite. No claim is made that any such block has occurred, or that the unrestricted verified depth cutoff improves.

## Local closure and the small exact optimization

Divide all offsets by two; a forbidden site of half-offset u creates a divisor p when the original prime start is -2u mod p. For a prime p>2 let M_p be the set of half-offset residues missing from the 101 marked sites. If M_p consists of exactly one residue, each unmarked site in that residue is forced composite when all marked sites are prime and the start exceeds p. Conversely, any remaining single site is admissibly insertable: it blocks at most one of the missing residues at each p, and none of those p where just one was missing. Only p<=101 can have had a singleton missing set.

For joint insertion, a surviving prime pattern must leave one residue in M_p unused for each p. Choose one such residue at each p, and omit the union of the corresponding groups of free sites. Maximizing extra sites is equivalent to minimizing the size of this union. If some residue in M_p meets no free site, p can contribute the empty set and be dropped from the optimization. After singleton closure, the entire active prime list is {37,59,61} for the 24 words with 50 free sites, and {37,41,59,61} for the other 56. It suffices to check p<=153, since even with all free sites included the set has at most 153 elements. At most 256 combinations per word remain.

| Free sites | Additional sites that must be omitted at optimum | Maximum extra sites | Distinct maximizers per word | Words |
|---:|---:|---:|---:|---:|
| 50 | 4 | 46 | 1 | 12 |
| 50 | 5 | 45 | 3 | 12 |
| 52 | 6 | 46 | 1 | 28 |
| 52 | 7 | 45 | 4 | 16 |
| 52 | 7 | 45 | 3 | 12 |

For instance, for the first listed word its unique maximal extension uses every free site except original offsets 22, 112, 466, and 540. For conditional exact population, keep any selected admissible extension and assign the other skipped sites distinct auxiliary primes above 946. Those congruences do not hit any marked site, and Dickson can then be applied to the required prime positions along the chosen progression.

## Smaller CRT certificates for consecutiveness

For the original, unextended 101-site words, one does not need a distinct big auxiliary prime for every unmarked offset. First fix the singleton residues; then greedily choose one more permitted residue at an unused prime, maximizing newly covered free sites. All 80 words are covered by at most 42 odd primes, never above 379. Including the odd-start modulus 2, the constructive progression moduli have 63 to 77 decimal digits. The code checks every marked position is coprime to the selected modulus and every skipped odd site has a forced divisor. This is a much smaller sufficient CRT certificate for the conditional consecutive-block argument; neither the modulus nor the number of primes is claimed optimal.

## Replay

Pass the Markdown source of the linked witness bank as the JavaScript string `source`; the final two lines extract its word list. The code runs only residue and covering checks, not a search for prime occurrences.

```js

function study(words){
 function primes(n){const a=[];for(let p=2;p<=n;p++)if(a.every(q=>q*q>p||p%q))a.push(p);return a;}
 if(words.length!==80||new Set(words).size!==80)throw Error("word bank");
 const P=primes(379).filter(p=>p>2),pc=n=>{let c=0;for(;n;n&=n-1n)c++;return c;};
 const hist={},active={};let maxNumber=0,maxPrime=0,minDigits=100,maxDigits=0,maxCases=0;
 const only=[];
 for(const [i,w] of words.entries()){
  const X=[0];for(const g of w)X.push(X.at(-1)+Number(g));
  if(X.length!==101||X.at(-1)!==473)throw Error("span");
  const set=new Set(X),U=Array.from({length:474},(_,i)=>i).filter(i=>!set.has(i));
  const unused=P.map(p=>{const f=new Set(X.map(x=>x%p));return [p,Array.from({length:p},(_,a)=>a).filter(a=>!f.has(a))];});
  if(unused.some(([p,T])=>!T.length))throw Error("admissibility");
  const forced=unused.filter(([p,T])=>T.length===1).map(([p,T])=>[p,T[0]]);
  const free=U.filter(u=>!forced.some(([p,r])=>u%p===r));
  const Z=unused.filter(([p])=>p<=153).map(([p,T])=>[p,T.map(r=>free.reduce((s,x,j)=>x%p===r?s|(1n<<BigInt(j)):s,0n))]).filter(([p,T])=>T.every(Boolean));
  const name=Z.map(([p])=>p).join(',');active[name]=(active[name]||0)+1;
  const prod=Z.reduce((s,[p,T])=>s*T.length,1);maxCases=Math.max(maxCases,prod);
  let min=Infinity,sets=new Set(),opt=0n;
  function dfs(k,used){
   if(k===Z.length){
    const z=pc(used);if(z<min){min=z;sets.clear();opt=used;}if(z===min)sets.add(used);return;
   }
   for(const t of Z[k][1])dfs(k+1,used|t);
  }
  dfs(0,0n);
  const tag=[free.length,min,free.length-min,sets.size].join(',');
  hist[tag]=(hist[tag]||0)+1;
  if(i===0)only.push(free.filter((x,j)=>opt>>BigInt(j)&1n).map(x=>2*x));

  const installed=forced.slice(),left=new Set(free);
  const pool=unused.filter(([p,T])=>T.length>1);
  while(left.size){
   let best=null;
   for(const [j,[p,T]] of pool.entries()){
    const allow=new Set(T),M=new Map();
    for(const a of left){const r=a%p;if(allow.has(r)){if(!M.has(r))M.set(r,[]);M.get(r).push(a);}}
    for(const [r,A] of M)if(!best||A.length>best[2].length)best=[j,r,A];
   }
   if(!best)throw Error("no cover");
   const [j,r,A]=best,[p]=pool.splice(j,1)[0];
   installed.push([p,r]);for(const a of A)left.delete(a);
  }
  if(U.some(a=>!installed.some(([p,r])=>a%p===r)))throw Error("coverage");
  if(installed.some(([p,r])=>X.some(a=>a%p===r)))throw Error("obstruction");
  maxNumber=Math.max(maxNumber,installed.length);maxPrime=Math.max(maxPrime,...installed.map(([p])=>p));
  const digits=(2n*installed.reduce((s,[p])=>s*BigInt(p),1n)).toString().length;
  minDigits=Math.min(minDigits,digits);maxDigits=Math.max(maxDigits,digits);
 }
 return {hist,active,maxCases,maxNumber,maxPrime,minDigits,maxDigits,firstExcluded:only[0]};
}
// Extract the quoted bank from the referenced Markdown result.
const words=[...source.matchAll(/"([1-8]{100})"/g)].map(m=>m[1]);
console.log(study(words));

```
