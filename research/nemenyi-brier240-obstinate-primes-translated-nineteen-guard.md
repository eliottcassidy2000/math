# The 19-guard Brier repair gives prime coefficients obstinate in both signs

Start with [Hadamard's 24 sharp fixed-base 19-guard templates](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md). Closing those templates under common translation of exponent phases gives exactly **2,880 distinct CRT progressions**. A single auxiliary modulus, **127**, turns them into **58,560 distinct progressions** whose positive members are all Brier numbers and avoid both signed additive representations. Every one of these progressions contains infinitely many primes by Dirichlet. The auxiliary modulus addresses a different job: it does not become a twentieth Brier covering prime.

## Why the signed covers transfer

On each prime of order (d), an exponent (m) in the additive problem is paired with (-m\pmod d) in the multiplicative cover. From (p\mid k2^{-m}\pm1) we get (p\mid k\pm2^m). Thus every (k+2^m) and every nonzero (|k-2^m|) has a divisor in the Brier support. The only possible additive prime exception would be (k=2^m\pm p) for a selected guard (p); the plus expression cannot equal its divisor because the representatives here already exceed the guards.

The power subgroup modulo 127 is ({1,2,4,8,16,32,64}). For each support retain the nonzero residues outside all the translates (H+p) and (H-p). The three distinct supports allow 20, 21 and 20 residues, respectively. Trial enumeration shows every smaller auxiliary prime not already in the support has no nonzero safe residue by this exclusion test. The auxiliary class is coprime to 127, and the Brier coefficient is nonzero at each of its guard primes and odd, so every extended class is reduced. This is a statement about that one-auxiliary-prime rule, not about excluding the exceptional equalities by any possible method.

## Translation and exact family sizes

The old retained phases have least common period 120. Thus two of the fixed-base templates could be related only by 0 or 120 within the 240-clock. In fact 120 pairs the templates: it changes the order-16 phase by 8, the order-48 phases by 24, and exchanges the assignments to the final plus holes at 78 and 198. There are 12 free translation orbits of size 240, four for each guard support. Hence the class counts are (12\cdot240=2880) and (4\cdot240(20+21+20)=58560). Different supports give different progression moduli; equal moduli were compared by their least positive residue.

The smallest odd representative among translated 19-guard templates (before imposing the auxiliary condition) is
```
2112160014696968603494993770632257322853164749194779
```
The smallest representative in the constructed mod-127 subfamily is
```
66456980463909935059834283217476329112068247005436099
  mod 10340376412996037614071237949045187799504008468213815875390
```
Its auxiliary residue is 24. These are minima within the specified finite families, not claims of global Brier or obstinate minimality, and primality of the least representative is not asserted. The displayed infinitely-many-primes conclusion is by Dirichlet instead.

## Replay
Run the code from the [pinned 19-guard note](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) to obtain its array R of 24 repairs. Then run:
```js
function isPrimeSmall(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function residues(P,q){
 const H=[1];for(let x=2%q;x!==1;x=2*x%q)H.push(x);
 const no=new Set(H.flatMap(h=>P.flatMap(p=>[(h+p)%q,((h-p)%q+q)%q])));
 return Array.from({length:q-1},(_,i)=>i+1).filter(x=>!no.has(x));
}
const base=new Set(),aux=new Set(),types=new Map();
let minBase=null,minAux=null,minMod=null;
for(const z of R){
 const {primes:P,crt}=z.keys[0], [x,M]=crt.map(BigInt),W=M/2n;
 for(let q=3;q<127;q+=2)if(isPrimeSmall(q)&&!P.includes(q)&&residues(P,q).length)throw Error(q);
 const ok=residues(P,127);types.set(P.slice().sort((a,b)=>a-b).join(),ok.length);
 let iv=1n;while((M*iv)%127n!==1n)iv++;
 let c=x%W;
 for(let t=0;t<240;t++){
  const k=c&1n?c:c+W;
  base.add([k,M].join());
  if(minBase===null||k<minBase)minBase=k;
  for(const r of ok){
   const j=(BigInt(r)-k%127n+127n)*iv%127n;
   const y=k+M*j;
   aux.add([y,127n*M].join());
   if(minAux===null||y<minAux){minAux=y;minMod=127n*M;}
  }
  c=(c+(c&1n?W:0n))/2n;
 }
 if(c!==x%W)throw Error("period");
}
if(base.size!==2880||aux.size!==58560||String([...types.values()].sort())!=="20,20,21"||
 String(minBase)!=="2112160014696968603494993770632257322853164749194779"||
 String(minAux)!=="66456980463909935059834283217476329112068247005436099"||
 String(minMod)!=="10340376412996037614071237949045187799504008468213815875390")throw Error([base.size,aux.size,minBase,minAux,minMod]);
```
