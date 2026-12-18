# Periodic hub phase resets have the same coefficient as dilation

A passing window can choose a separate starting residue at every prime. On a periodic physical hub tape, measure instead how often the absolute phase **must change** as one visits a periodic nonempty set of passing windows. Suppose the selected windows have fixed finite depth and cover all physical returns (equivalently their maximum start gap is no greater than the window depth). This includes the [density maximizers at depths 8 and 9](https://github.com/eliottcassidy2000/math/blob/9c49adda362c61a793c15657eff560b747bae533/research/gilbreath-hub-exact-depth-eight-nine-packing-densities.md) and [Riemann's depth-ten tape](https://github.com/eliottcassidy2000/math/blob/9e5ea9fe950aaf8fb4631700fb47a7c74bb7ebd1/research/riemann-gilbreath-tight-spacing-runs-and-density.md).

For a fixed tape with period q returns, divide offsets by six and put M=10010 and Q=qM. Let T⊂[0,Q] be its period endpoint set, including 0,Q. Write G(a) for the largest gap of aT modulo Q, with 0,Q included, and let ρ_p be the minimum limiting rate of resets at prime p **per physical return**, not per selected start. Only include primes at which each individual selected window is admissible. With the tape fixed and Y tending to infinity,
```
 Σ_(eligible p≤Y) ρ_p = K log log Y + O(1),
 K = (1/φ(Q)) Σ_(a unit mod Q) M/G(a).
```
This K is exactly the [fixed-tape logarithmic dilation rate](https://github.com/eliottcassidy2000/math/blob/bc0af7b25b06e3f7e9c8e2e31472ef97bfb56ab7/research/littlewood-gilbreath-periodic-hub-exact-dilation-price.md) of that same tape, not the optimum obtained by varying the tape. A local packing extremizer and a phase-reset minimizer need not coincide.

## One common phase can cover about G(a)p/M physical returns

Fix a sufficiently large prime p and set a=p⁻¹ mod Q. For complete periods, divide the absolute phase by Q modulo p. Consecutive periods then translate by one, so the longest sequence of complete periods with a common phase is the largest cyclic gap between the forbidden residues −Q⁻¹t (t∈T), minus one. Representatives are ((a t mod Q)p−t)/Q. After cyclic ordering, their largest gap is G(a)p/Q+O(1): the order of distinct chamber coordinates is preserved for p>Q, the offset corrections are bounded by one, and the two endpoint copies supply the wrap. Thus the longest coherent complete-period interval in returns is G(a)p/M+O(q).

Starting at an arbitrary selected window instead of a period boundary loses or gains at most a bounded number of returns. An upper bound follows by dropping the two incomplete periods. For a lower bound, enclose the interval by complete periods and choose it shorter by the two boundary allowances plus the maximum start gap and the fixed window depth. Any union of consecutive selected windows fills the physical return interval between its ends, by the assumed overlap. Hence at each selected start the maximum **distance to the next selected start after a coherent segment** is G(a)p/M+O(1), uniformly in the source start modulo q.

Use greedy longest coherent segments for each prime. It is optimal on any finite prefix by an exchange: the greedy first segment consumes at least as much as any valid first segment, and deleting redundant starts from subsequent segments keeps them valid and cannot increase their number. For a fixed p with no globally usable phase, the greedy jump depends only on the selected start modulo q, so this finite-state procedure has an eventual mean rate. A globally usable phase just gives rate zero. The large-prime step bounds give
```
ρ_p = M/(G(a)p) + O(p⁻²)
```
with constants depending only on the fixed tape and the selected phases' start pattern. All sufficiently large primes are eligible, and the error sums absolutely. Apply [Williams's Mertens theorem for fixed arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) to each inverse-prime class to obtain the stated law. The sum is of separate prime-optimal reset counts; it does not require changes at different primes to occur at common boundaries.

## Checked coefficients for the three extremal packing examples

| Window depth | Physical period | Reset coefficient K |
|---|---:|---:|
| 8 | 16 | 30.67525550718… |
| 9 | 14 | 30.81174886640… |
| 10 | 6 | 31.68538138059… |

Generate the offset table O from the [standalone return compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/b31ed421b7d910dcf2a7f77e8bfc9926ba537ee2/abstract-concepts/gilbreath-periodic-hub-optimal-two-word-alphabet.md). The following keeps exact gap histograms and floors each rational summand at scale 10¹⁴. The error in a displayed coefficient is less than 10⁻¹⁴ before decimal display.

```js

function price(WW){
 const M=10010,q=WW.length,Q=q*M,gcd=(a,b)=>b?gcd(b,a%b):a;
 const X=WW.map(i=>O[i].map(o=>o/6)), D=X[0].filter(o=>X.every(w=>w.includes(o)));
 const U=[...new Set(X.flat())].filter(o=>!D.includes(o)), incidence=U.map(o=>X.flatMap((w,i)=>w.includes(o)?[i]:[]));
 const hist=new Map();let count=0;
 for(let A=1;A<M;A++)if(gcd(A,M)===1){
  const D1=D.map(o=>o===M?M:A*o%M).sort((a,b)=>a-b);
  const gaps=D1.slice(1).map((b,i)=>[D1[i],b,[]]);
  const u=U.map(o=>A*o%M);u.forEach((b,i)=>gaps.find(([l,h])=>l<b&&b<h)[2].push(i));gaps.forEach(g=>g[2].sort((i,j)=>u[i]-u[j]));
  gaps.sort((x,y)=>(y[1]-y[0])-(x[1]-x[0]));
  for(let a=A;a<Q;a+=M)if(gcd(a,Q)===1){
   let best=0;
   for(const [lo,hi,idx] of gaps){
    if(hi-lo<=best)break;
    const last=Array(q).fill(lo);
    for(const i of idx){const t=(a*U[i]-u[i])/M;for(const j of incidence[i]){const h=(a*j+t)%q;best=Math.max(best,u[i]-last[h]);last[h]=u[i];}}
    best=Math.max(best,...last.map(x=>hi-x));
   }
   hist.set(best,(hist.get(best)??0)+1);count++;
  }
 }
 let Z=0n;for(const [g,n] of hist)Z+=BigInt(n)*(10n**14n*10010n/BigInt(g));
 return {q,count,z:String(Z),C:Number(Z)/count/1e14,hist:hist.size};
}
const sampleWords=[[38,101,37,75,61,16,92,64,56,100,56,27,92,40,87,25],[47,102,41,66,3,65,75,38,30,41,102,15,71,3],[17,3,15,102,40,72]];
const got=sampleWords.map(price);
if(JSON.stringify(got.map(a=>[a.q,a.count,a.z,a.hist]))!==
 '[[16,46080,"141351577377126847556",360],[14,40320,"124232971429338149972",359],[6,11520,"36501559350448958298",329]]')throw Error(JSON.stringify(got));
```

When a phase changes, the physical tape still does not change. This compares local arithmetic obstructions, not consecutive-prime runs or the leading wall of Gilbreath's conjecture.
