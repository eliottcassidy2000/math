# The 6/12 two-phase lift stops at seven even with unlimited input exceptions

The [four-exception wheel obstruction](https://github.com/eliottcassidy2000/math/blob/8ff71dd707b72a385686785f4ac765c2a442454e/research/gilbreath-six-twelve-two-phase-lift-exact-prime-wheel.md) does not need its cap of four 12s in either input. In the same nonstrict model, **no pair of admissible inputs of length eight or more lifts to an admissible 6/12 output**. The three primes 5,7,11 suffice jointly. Keeping only 5 and 7 leaves 26 triples of input pair and output word at width eight. At width seven the unrestricted full wheel still gives exactly 12 ordered input/output triples, so lifting the cap introduces no new ones at the boundary.

Enumerate the output word first; this makes it unnecessary to enumerate pairs with any exception budget. Encode its 12s by bits e. The required interleaved input second row is exactly Δ³e; split it into its two parities, and each parity has exactly two input gap-word preimages under Δ (complements). As soon as an output prefix fills the field at 5,7,11 discard it. At width eight test all four ordered choices for the two recovered input words against the same wheel. This exhausts the finite problem; a longer valid lift would restrict to the same width-eight input/output prefixes. Divide all offsets by 6 when working modulo these primes, which does not change the coverage tests. The prime conditions at 2 and 3 are automatic. At width seven no prime larger than 13 can obstruct; the full-wheel replay retains the relevant primes.

```js
function frontier(max,bank){
const primes=bank, E=[], out=Array.from({length:max+1},()=>({worst:Infinity,total:Infinity,example:null,n:0}));const full=primes.map(p=>2**p-1);
const fold=a=>a.slice(1).map((x,i)=>x^a[i]);
const integrate=(a,b)=>{let w=[b];for(const x of a)w.push(w.at(-1)^x);return w};
const legal=a=>{let x=0, masks=primes.map(()=>1);for(const e of a){x+=1+e;for(let i=0;i<primes.length;i++){masks[i]|=1<<(x%primes[i]);if(masks[i]===full[i])return false}}return true};
function walk(x,masks){
 if(E.length%2===1&&E.length>=5){let n=(E.length+1)/2, v=fold(fold(fold(E))), R=out[n];
 const words=[0,1].map(k=>[0,1].map(b=>integrate(v.filter((_,j)=>j%2===k),b)).filter(legal));
 for(const a of words[0])for(const b of words[1]){R.n++;let p=a.reduce((x,y)=>x+y,0),q=b.reduce((x,y)=>x+y,0),s=Math.max(p,q);R.total=Math.min(R.total,p+q);if(s<R.worst){R.worst=s;R.example=[E.slice().join(""),a.join(""),b.join("")]}}
 }
 if(E.length===2*max-1)return;
 for(let b=0;b<=1;b++){let y=x+1+b;let z=masks.map((s,i)=>s|(1<<(y%primes[i])));if(z.some((s,i)=>s===full[i]))continue;E.push(b);walk(y,z);E.pop();}
}
walk(0,primes.map(()=>1));return out;
}
if(frontier(8,[5,7])[8].n!==26||frontier(8,[5,7,11])[8].n!==0)throw Error("width eight");
const y=frontier(7,[5,7,11,13])[7];
if(y.n!==12||y.worst!==3||y.total!==5)throw Error("width seven");
```

For width eight, the mod-{5,7} survivors show why an extra marked residue constraint matters even after the pair of phase tracks is known. This is local admissibility, not a claim of actual prime realization or a prime-2 wall theorem.
