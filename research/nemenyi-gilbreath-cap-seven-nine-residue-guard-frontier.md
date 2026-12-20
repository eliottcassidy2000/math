# All twelve cap-seven nine-transition shapes have small exact adjacency guards

For the twelve lane-zero nine-transition words in [Euler's actual-prime replay](https://github.com/eliottcassidy2000/math/blob/24325d1e24600a50cd68a1d53ec9d809c9a7df1a/research/euler-gilbreath-cap-seven-nine-at-trillion.js), the least possible largest prime in a complete small-prime adjacency guard is as follows.
```
word          span  omitted odd addresses  cutoff
376515451545   102  39                     31
376515451567   110  43                     37
765154515451    98  37                     31
765154515673   110  43                     37
651545154515    94  35                     31
515451545156    94  35                     31
154515451567    98  37                     31
545154515673   102  39                     31
724272427242    90  33                     23
724272427246    98  37                     29
242724272427    90  33                     23
642724272427    98  37                     29
```
This is a shape-level optimum over start residues, not a factor bound for every realization. In particular the actual consecutive hit at 591,027,781,433 has a skipped site with least divisor 334,177. A *different* CRT class for exactly that same shape guards everything through 37:
```
N ≡ 895150698083 (mod 7420738134810).
```
Any marked prime hit on this new class is automatically consecutive once N>37. The first hit on that class is not known. Its initial representative is not assumed to be a hit.

## Exact decision procedure

For prime p in the candidate cutoff, attach a mask to every residue a such that no selected offset is congruent to a modulo p. The mask contains precisely the holes congruent to a, which would be composite at start N≡−a. Choose at most one mask per prime to cover every hole. CRT realizes any such set of choices; primes above the cutoff do not obstruct the remaining tuple because the original shape is admissible. (The replay uses cutoffs ≥23, while each shape has only 13 marks.) The algorithm branches on a named uncovered hole having the fewest available mask choices, and marks the respective prime as spent. This is complete because every successful cover must contain one of those choices. A maximal per-prime size bound on the residual holes safely prunes; memorizing just the residual hole mask and spent primes is exact because the earlier covered holes never reappear.

```js
const words=["376515451545","376515451567","765154515451","765154515673","651545154515","515451545156","154515451567","545154515673","724272427242","724272427246","242724272427","642724272427"], expected=[31,37,31,37,31,31,31,31,23,29,23,29];
const primes=[3,5,7,11,13,17,19,23,29,31,37];
const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
function cover(w,cutoff){
  const z=[0];for(const c of w)z.push(z.at(-1)+2*+c);
  const holes=Array.from({length:z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!z.includes(x));
  const key=holes.map((_,i)=>1n<<BigInt(i)); let U=(1n<<BigInt(holes.length))-1n;
  const P=primes.filter(p=>p<=cutoff), R=P.map((p,i)=>{
    const D=[];
    for(let a=0;a<p;a++)if(!z.some(x=>x%p===a)){
      const b=holes.reduce((s,h,j)=>h%p===a?s|key[j]:s,0n);
      D.push({p,a,b,flag:1n<<BigInt(i)});
    }
    return D;
  });
  const options=key.map(x=>R.flat().filter(d=>d.b&x));
  const fail=new Set(), forced=[];let used=0n;
  function visit(U,used){
    if(!U)return [];
    let upper=0; for(let i=0;i<R.length;i++)if(!(used>>BigInt(i)&1n))
      upper+=Math.max(0,...R[i].map(d=>pop(d.b&U)));
    if(upper<pop(U))return null;
    const id=U.toString(32)+":"+used.toString(32);
    if(fail.has(id))return null;
    let L=null;
    for(let j=0;j<key.length;j++)if(U&key[j]){
      const a=options[j].filter(d=>!(d.flag&used));
      if(L===null||a.length<L.length)L=a;
    }
    for(const d of L.sort((a,b)=>pop(b.b&U)-pop(a.b&U))){
      const ext=visit(U&~d.b,used|d.flag);
      if(ext)return [[d.p,d.a],...ext];
    }
    fail.add(id);return null;
  }
  for(const D of R)if(D.length===1){const [d]=D;U&=~d.b;used|=d.flag;forced.push([d.p,d.a]);}
  const a=visit(U,used);return a===null?null:[...forced,...a];
}
const minima=words.map(w=>primes.find(p=>cover(w,p)!==null));
if(String(minima)!==String(expected))throw Error("minimum cutoff");
console.log(minima,cover("765154515673",37));
```
For the displayed CRT class, the residue guards (listed as (p,a), meaning N≡−a mod p) are
```
[[3,1],[5,2],[7,2],[11,7],[13,8],[17,6],[19,1],[23,4],[29,25],[31,18],[37,24]]
```
The real nine-transition hit and the cheaper existential guard therefore answer different questions: one certifies what happened at a specific start, the other certifies what would happen on a designated progression if the marked primes occur. The formula does not change the degree-three row ceiling or prove unbounded actual attainment.
