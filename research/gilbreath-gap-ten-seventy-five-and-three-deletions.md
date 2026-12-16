# Gap cap ten permits at most 75 consecutive primes

The [gap-eight finite certificate](https://github.com/eliottcassidy2000/math/blob/41cf0c504ab4b1ff00440b6c4c28ba1ec94cfff9/research/gilbreath-gap-eight-finite-admissible-run-certificate.md) extends to the next cap, with a rigid final geometry:

- **Unconditionally**, a run with full gaps at most ten has at most **75 consecutive primes**. The initial run from 2 through 113 gives **30**.
- Exactly six normalized 75-site patterns survive all prime wheels. All have diameter 450, and they form three reflection pairs. Thus **Dickson implies that 75 is attained**. No actual 75-prime instance is asserted.
- The last cut has a simple form: through prime 31 there are two reflected 76-site parents. Both fill every residue mod 37. Each has exactly three single-site deletions surviving the gap cap and attaining 75. In one parent the removable offsets are \(\{212,240,426\}\).

## Exact wheel recursion

Start with \(P=19\#=9,699,690\), cut the reduced residue clock at gaps strictly greater than ten, and discard components under 75 slots. The wrap is cut at the gap from 1 to 23, since all intervening positive integers share a factor with \(P\). Therefore scanning from 23 to \(P+1\) visits exactly one period of components. A genuine prime run above 37 is a subsequence of one component. On adjoining a new prime \(q\), remove one entire residue class \(r\bmod q\), re-cut at every long gap, and discard each component under 75 again. Every \(r\) is scanned, including choices missing the component. Normalizing a component by translation loses nothing: it merely permutes these \(q\) choices at future unused primes. A genuine run cannot cross one of the new gaps. This proves completeness without scanning the enormous primorial through 37.

When normalized component size is at least 75, the wheel through 23 leaves two, each of size 79; through 29 it leaves two of size 77; through 31 it leaves two of size 76 and two of size 75. Through 37 only six size-75 components remain, all obtained by the parent deletions. Every one independently passes admissibility at each prime at most 75; larger primes cannot be covered by 75 sites. The run containing any prime at most 37 is contained in the initial prefix, because the prefix from 2 to 113 itself has every gap at most ten and the next gap to 127 is fourteen. This handles all possible small-prime exceptions. Dickson plus the [composite guard](https://github.com/eliottcassidy2000/math/blob/b3e038df1ee002b035afde626529bad6b685cce7/research/gilbreath-generic-rail-consecutive-prime-guard-linear-log-modulus.md) would realize every one of the six templates as actual consecutive primes.

~~~js
const P=9699690,G=10,N=75,A=new Uint8Array(P);
for(const p of [2,3,5,7,11,13,17,19])for(let j=0;j<P;j+=p)A[j]=1;
let V=[],v=[];
const flush=()=>{if(v.length>=N)V.push(v.map(x=>x-v[0]));v=[];};
for(let x=23;x<=P+1;x+=2)if(!A[x%P]){
 if(v.length&&x-v.at(-1)>G)flush();
 v.push(x);
}
flush();
function add(V,p) {
 const S=new Map();
 for(const u of V)for(let c=0;c<p;c++){
  let w=[];
  const add=()=>{if(w.length>=N){const z=w.map(x=>x-w[0]);S.set(z.join(),z);}w=[];};
  for(const x of u)if(x%p!==c){if(w.length&&x-w.at(-1)>G)add();w.push(x);}
  add();
 }
 return [...S.values()];
}
const assert=b=>{if(!b)throw Error('failed certificate');};
const steps=[];
let parents;
for(const p of [23,29,31,37]){
 V=add(V,p);steps.push(V.map(v=>v.length).sort((a,b)=>a-b).join(','));
 if(p===31)parents=V.filter(v=>v.length===76);
}
assert(steps.join('|')==='79,79|77,77|75,75,76,76|75,75,75,75,75,75');
const reflect=v=>v.map(x=>v.at(-1)-x).reverse().join();
const key=new Set(V.map(v=>v.join()));
assert(V.every(v=>v.at(-1)===450&&key.has(reflect(v))&&reflect(v)!==v.join()));
const drops=parents.map(p=>V.filter(v=>v.every(x=>p.includes(x)))
 .map(v=>p.find(x=>!v.includes(x))).sort((a,b)=>a-b).join(',')).sort();
assert(drops.join('|')==='212,240,426|24,210,238');
for(const p of parents)assert(new Set(p.map(x=>x%37)).size===37);
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73])
 assert(V.every(v=>new Set(v.map(x=>x%p)).size<p));
const S=Array.from({length:128},(_,x)=>x).filter(x=>x>1&&
 !Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,i)=>i+2).some(d=>x%d===0));
assert(S.length===31&&S.at(-2)===113&&S.at(-1)===127&&S.slice(1,-1).every((x,i)=>x-S[i]<=10));
~~~

The constrained-geometry conclusion is exact even in the absence of a prime-tuple theorem. The remaining gap between 30 and 75 is a simultaneous-primality question, not a missing wheel.
