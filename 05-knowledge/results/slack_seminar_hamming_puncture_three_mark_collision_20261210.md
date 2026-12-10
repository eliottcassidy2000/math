# Three marked deletions can still miss the affine geometry

The [single-deletion reconstruction in dependency dimension three](slack_seminar_fano_single_deletion_deck_reconstructs_rank_three_20261210.md) is not the start of an unrestricted one-mark principle. There is a 32-error pair whose full boundary resolvents agree after **every set of at most three marked deletions**, but the fourth mark separates the pair. Shorten both at a fixed coordinate first and this also gives a 31-error pair surviving every two-mark readout, separated by three. Neither size is asserted minimal.

Use the two length-32 dependency codes \(RM(2,5)\) and the extended binary quadratic-residue code at 31. These classical codes are among the five extremal Type II codes in the [Conway–Pless classification](https://www.sciencedirect.com/science/article/pii/0097316580900576); the generators and incidence calculation below are independent of classification. They are even, dimension 16, distance 8 and hence give distinct-site affine configurations of affine dimension 15. Both have ledger
\[
 1+620z^8+13888z^{12}+36518z^{16}+13888z^{20}+620z^{24}+z^{32}.
\]

## Why all three marks fail

For each fixed weight \(w=8,12,16,20,24,32\), the number of codewords whose support contains a specified triple is independent of the triple and is the same in both codes:
\[
 (7,\ 616,\ 4123,\ 3192,\ 253,\ 1).
\]
The short replay verifies this for every triple, at every nonzero weight. Lower incidences agree by summing the triple incidences over completions. Inclusion-exclusion now shows that the number of weight-\(w\) codewords avoiding *any* mark set of at most three sites is the same in the two codes. A deletion shortens the dependency code, so these are literally the post-deletion weight ledgers. Under the [channel moment correspondence](slack_seminar_hamming_puncture_high_root_affine_dependency_census_20261210.md), the whole spectra agree for those probes, not just the high root. This applies in the sparse regime \(m=2^d>128\), using affine embeddings of the two configurations.

## Fourth mark: different incidence geometries

For four marked sites with \(b\) weight-eight supports through them, the number surviving is
\[
 620-4(155)+6(35)-4(7)+b=182+b.
\]
The histograms of \(b\), not of the counts after avoiding, are:

| Code | Four-mark incidence \(b\) (multiplicity) |
|---|---|
| Reed–Muller | \(1\) (34720), \(7\) (1240) |
| Quadratic residue | \(0\) (11160), \(1\) (12400), \(2\) (7440), \(3\) (3720), \(4\) (1240) |

In the Reed–Muller code a weight-eight support is an affine three-flat in \(AG(5,2)\); four points lie in seven such flats if they form a plane, or in one if their affine span is a three-flat. The quadratic-residue code lacks the seven-fold incidence entirely. This separates the codes without using their known automorphism groups.

For the length-31 examples take the shortening at coordinate 31 (the extension coordinate in the quadratic-residue construction). The corresponding histogram restricted to four-mark sets containing 31 is \(1\) (4340), \(7\) (155) for Reed–Muller, versus \(0\) (1395), \(1\) (1550), \(2\) (930), \(3\) (465), \(4\) (155) for quadratic residue. The equality through three original marks gives equality through two new marks, and this restricted fourth-mark histogram proves inequivalence.

## Replay

The quadratic-residue generator is the span of cyclic shifts of the nonzero-square indicator mod 31, with one coordinate added for even parity. The Reed–Muller generator is evaluation of all monomials of degree at most two on five binary variables. This program checks basis ranks and orthogonality, enumerates the two codeword spans, verifies all triple incidences and prints the four-mark histograms.

```js
const check=()=>{
const n=32;
function wt(x){let r=0;for(;x;x&=x-1)r++;return r;}
function support(x){let r=[];for(;x;x&=x-1)r.push(31-Math.clz32(x&-x));return r;}
function choose(n,k){let p=1;for(let j=1;j<=k;j++)p=p*(n-j+1)/j;return p;}
function span(B){let A=[0];for(let b of B)A=A.concat(A.map(a=>(a^b)>>>0));return A;}
function independent(words){let b=[];for(let x of words){for(let y of b)x=Math.min(x>>>0,(x^y)>>>0);if(x)b.push(x);}return b;}
let QR=0;for(let k=1;k<31;k++)QR|=1<<(k*k%31);
const Q=independent(Array.from({length:31},(_,i)=>((QR<<i)|(QR>>>(31-i)))&0x7fffffff))
 .map(x=>(x|((wt(x)&1)<<31))>>>0);
const M=[];
for(let u=0;u<32;u++)if(wt(u)<=2){let row=0;for(let x=0;x<32;x++)if((x&u)===u)row|=1<<x;M.push(row>>>0);}
const expected={0:1,8:620,12:13888,16:36518,20:13888,24:620,32:1};
const out=[];
for(const B of [M,Q]){
 if(B.length!==16||independent(B).length!==16||B.some(x=>B.some(y=>wt(x&y)%2)))throw Error("not self-dual");
 let census={},D3={},D4=new Uint16Array(1<<20);
 for(const x of span(B)){
  let S=support(x), w=S.length;census[w]=(census[w]||0)+1;
  if(!D3[w])D3[w]=new Uint16Array(1<<15);
  const A=D3[w];
  for(let i=0;i<w;i++)for(let j=i+1;j<w;j++)for(let k=j+1;k<w;k++){
   const ix=S[i]+32*S[j]+1024*S[k];A[ix]++;
   if(w===8)for(let l=k+1;l<w;l++)D4[ix+32768*S[l]]++;
  }
 }
 if(JSON.stringify(census)!==JSON.stringify(expected))throw Error("ledger");
 for(let [w,h] of Object.entries(census))for(let i=0;i<32;i++)for(let j=i+1;j<32;j++)for(let k=j+1;k<32;k++){
  if(D3[w][i+32*j+1024*k]!==h*choose(+w,3)/choose(32,3)) throw Error("3-design");
 }
 let h={};
 for(let i=0;i<32;i++)for(let j=i+1;j<32;j++)for(let k=j+1;k<32;k++)for(let l=k+1;l<32;l++){
  const r=D4[i+32*j+1024*k+32768*l];h[r]=(h[r]||0)+1;
 }
 let marked={};for(let i=0;i<31;i++)for(let j=i+1;j<31;j++)for(let k=j+1;k<31;k++){const r=D4[i+32*j+1024*k+32768*31];marked[r]=(marked[r]||0)+1;}out.push({h,marked});
}
return {census:expected,three:Object.fromEntries(Object.entries(expected).map(([w,a])=>[w,a*choose(+w,3)/choose(32,3)])),four:out};
};
console.log(JSON.stringify(check()));
```
