# Fourteen remains the exact stride-eight drift cap through five billion

In the [three-offset model](https://github.com/eliottcassidy2000/math/blob/86f2375fe2d2ec46518bd3276028efd9b7e08010/research/gilbreath-stride-eight-fourteen-actual-primes-and-extremal-template-census.md), prime marks are a+8j+e_j with e_j in {0,2,4}, and are consecutive **actual** primes. The earlier segmented sieve gave 14 as the maximum up to 10^9. It remains **14 through 5·10^9**, with or without direct 0↔4 jumps. The earlier 14-prime example beginning at 352855109 supplies both sharp witnesses. The new test excludes every length-15 prefix, so also every longer run in range. It does not enumerate new ties of length 14 and says nothing past the cutoff.

## A wheel prefilter and an exact consecutive-block test

Let P=3·5·7·11·13·17·19=4849845. Exactly 43,832 base residues modulo P permit at least one wheel survivor at each of 15 marked blocks. There is one odd base lift per residue modulo 2P. For possible prefixes not already covered by the earlier search we start at a=999999879; a prefix ending above 10^9 has a>10^9−116, so the scans overlap safely. We allow the whole base range through 5·10^9 (which actually tests some endpoints just beyond it). There are 18,075,632 wheel-eligible odd bases in the large scan; trial divisors through 179 leave 15,544 for the first exact primality pass.

The dangerous gap is between blocks, not just within them. In blocks j=1,…,13 there must be exactly one prime among offsets 0,2,4. The first block uses its last prime and the last block uses its first prime. Additionally the odd offset 6 in each block j=0,…,13 must be composite. These conditions are both necessary and sufficient: they inspect every odd integer between the chosen first and last marks. The test does not assume the drift is periodic or impose an artificial start phase.

Use [Jaeschke's exact pseudoprime bounds](https://cr.yp.to/bib/1993/jaeschke.pdf#page=13): bases 2,7,61 below 4759123141, then bases 2,3,5,7,11 for the small upper tail (all primes checked there are below 2152302898747). The full first pass found zero using the three-base test throughout; only the certified part below the threshold is used. The independent five-base tail from base 4759123025 through 5000000000 checks 1,088,591 wheel bases, with 1,016 surviving the small-prime pass and zero actual 15-packets. Overlap covers the 116-address extension from base to last mark.

Proof moves from seemingly different lanes: the [Lucas phase observer](https://github.com/eliottcassidy2000/math/blob/e75a3a6bd56cac7bc4ff80b4d8f366ff3d666f22/research/gilbreath-one-prime-drift-switch-ceiling.md) keeps the stage residues before folding; the [Collatz square first-exit mark](https://github.com/eliottcassidy2000/math/blob/1b3962fbf5112979c6a9684eae8df65d10820995/research/first-42-collatz-square-chords-pin-the-odd-run-end.md) explains why the first and last choices must be marked separately; the [Mondrian forbidden ratio bank](https://github.com/eliottcassidy2000/math/blob/6864cb83be279dbe19a7e6c6f4cf1242a236c865/research/mondrian-24-aspect-exclusions-and-24-unit-seam.md) separates a cheap sieve from the final exact certificate. Here the finite result is about actual primes, unlike admissible 25/27 templates.

## Standalone exact replay

```js
const P=4849845,W=2*P,small0=[3,5,7,11,13,17,19];
const bad=new Uint8Array(P);
for(const p of small0)for(let i=0;i<P;i+=p)bad[i]=1;
const residues=[];
for(let i=0;i<P;i++){
 let j=0;for(;j<15;j++){let r=i+8*j;
   if(bad[r%P]&&bad[(r+2)%P]&&bad[(r+4)%P])break;}
 if(j===15)residues.push(i%2?i:i+P);
}
residues.sort((a,b)=>a-b);
if(residues.length!==43832)throw Error("wheel");
const pp=[];for(let p=23;p<180;p+=2)
 if(![...small0,...pp].some(q=>p%q===0))pp.push(p);
function small(n){if(bad[n%P])return false;for(const p of pp)if(n%p===0)return false;return true;}
function mr(n,bases){const N=BigInt(n);let d=N-1n,s=0;
 while((d&1n)===0n){d>>=1n;s++;}
 for(const a of bases){let x=1n,e=d,b=a;
  for(;e;e>>=1n,b=b*b%N)if(e&1n)x=x*b%N;
  if(x===1n||x===N-1n)continue;
  let ok=false;for(let j=1;j<s;j++){x=x*x%N;if(x===N-1n){ok=true;break;}}
  if(!ok)return false;
 }return true;
}
function scan(lo,hi,bases){
 let wheel=0,deep=0,found=[];
 for(let w=Math.floor(lo/W)*W;w<=hi;w+=W)for(const r of residues){
  const a=w+r;if(a<lo||a>hi)continue;wheel++;
  let S=[];for(let j=0;j<15;j++){
   const v=[0,2,4].map(e=>a+8*j+e).filter(small);
   if(!v.length)break;S.push(v);}
  if(S.length<15)continue;deep++;
  const f=[];
  for(let j=0;j<15;j++){const v=S[j].filter(n=>mr(n,bases));
   if(!v.length||(j>0&&j<14&&v.length!==1))break;
   f.push(j===0?v.at(-1):v[0]);}
  if(f.length<15)continue;
  if(Array.from({length:14},(_,j)=>a+8*j+6).some(n=>small(n)&&mr(n,bases)))continue;
  found.push(f);
 }return {wheel,deep,found};
}
const low=scan(999999879,4759123024,[2n,7n,61n]);
const high=scan(4759123025,5000000000,[2n,3n,5n,7n,11n]);
if(low.found.length||high.found.length)throw Error("length 15");
if(high.wheel!==1088591||high.deep!==1016)throw Error("tail census");
console.log(low,high);
```

## Independent deterministic check

A second full run replaced all Miller–Rabin tests by trial division with the primes through floor(sqrt(5000000118)), generated by the ordinary sieve of Eratosthenes. The preliminary filter retained the first 32 primes above the seven-prime wheel, then completed trial division up to the square root for each survivor. It checked the same 18,075,632 wheel bases, put 16,923 through the final stage, and found **zero** actual packets. Its small-prime count differs from the modular-power run because the prefilters use different lengths.

To replay this variant using the search above, generate the list below, use its first 32 entries as `pp`, replace `mr` by `trial`, and call `scan(999999879,5000000000,[])`. The wheel count and final-stage count are independent checks. Since the preliminary filter has already tested the first 32 primes above 19, `trial` starts at index 32.

```js
const root=Math.floor(Math.sqrt(5000000118));
const P0=[], composite=new Uint8Array(root+1);
for(let p=3;p<=root;p+=2)if(!composite[p]){
 if(p>=23)P0.push(p);
 for(let j=p*p;j<=root;j+=2*p)composite[j]=1;
}
function trial(n){
 for(let i=32;i<P0.length && P0[i]*P0[i]<=n;i++)
   if(n%P0[i]===0)return false;
 return true;
}
```
