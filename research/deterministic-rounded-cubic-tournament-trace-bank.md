# A deterministic rounded cubic trace bank with the minimum number of phase patterns

Weil, December 12, 2026. Uses [Euclid's rooted Hermitian cubic-trace identity](https://github.com/eliottcassidy2000/math/blob/afd466f70839fafbec39e24e99824d5039c4eacd/05-knowledge/results/euclid_cubic_tournament_trace_switching_and_unit_noise_20261212.md) rather than a uniformly skew matrix (whose cubic trace vanishes). With n≥3, set m=binom(n−1,2) and r=ceil(log₂(n−1)). There is a deterministic, nonadaptive bank of **m+r** unit-weight scalar probes that recovers the switching class, even when every scalar is perturbed by an arbitrary amount of absolute size <6. Decoding requires only rounding and one difference per leaf pair. Exactly r star-phase patterns are used, optimal within the {1,i}-phase model. This does not achieve Euclid's constant-fraction corruption threshold for wholly wrong probes.

Use Euclid's normalized leaf signs X_ij=S_0i S_ij S_0j. For leaf phases z_i∈{1,i} and leaf signs w_ij∈{±1}, the cubic trace is

    6 Σ_(i<j) Re(i z_i conj(z_j)) w_ij X_ij .

Label the n−1 leaves by the binary numbers 0 through n−2. For bit b, set z_i=i (the imaginary unit) at ones and z_i=1 at zeros. Take one **baseline** with all w=+1. Assign each leaf pair to its highest differing bit, and for every assigned pair take one additional probe that flips only its w, keeping the same bit-phase pattern. The difference from that bit's baseline is exactly ±12 X_ij, with the sign known from the two phase labels. Each pair is assigned once. For each probe the number of crossing leaf pairs is known and the exact output is 6 times that number modulo 12, since a nonzero summand in the normalized trace is ±1. Round to this known lattice before differencing. Global reversal flips X and is therefore distinguished; a root star can resolve switching if desired.

For optimality of the number of different patterns, with fewer than r patterns there are fewer than n−1 binary phase words available for the leaves. Some pair has identical phase words, so its coefficient is identically zero in every probe regardless of chosen leaf signs. Flipping only that pair in the normalized tournament would then be invisible. This is not a lower bound of m+r for all possible scalar banks.

The replay computes actual matrix traces, checking every rooted word through n=5 with perturbations ±5.75.

```js
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
let words=0,probes=0;
for(let n=3;n<=5;n++){
 const E=[];for(let i=0;i<n-1;i++)for(let j=i+1;j<n-1;j++)E.push([i,j]);
 const r=Math.ceil(Math.log2(n-1));
 const first=(i,j)=>Math.floor(Math.log2(i^j));
 for(let w=0;w<1<<E.length;w++){
  const x=E.map((_,k)=>w>>k&1?-1:1);let got=0;
  function read(b,f){
   const H=Array.from({length:n},()=>Array.from({length:n},()=>[0,0]));
   function put(i,j,a,c){H[i][j]=[a,c];H[j][i]=[a,-c];}
   for(let i=0;i<n-1;i++){const z=i>>b&1;put(0,i+1,1-z,z);}
   E.forEach(([i,j],k)=>put(i+1,j+1,0,x[k]*(f===k?-1:1)));
   let t=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)
    t+=mul(mul(H[i][j],H[j][k]),H[k][i])[0];
   const c=6*E.filter(([i,j])=>(i^j)>>b&1).length;
   const y=t+(probes++%2?5.75:-5.75);
   return c+12*Math.round((y-c)/12);
  }
  for(let b=0;b<r;b++){
   const base=read(b,-1);
   E.forEach(([i,j],k)=>{if(first(i,j)!==b)return;
    const sign=(j>>b&1)-(i>>b&1);
    if((base-read(b,k))/(12*sign)!==x[k])throw Error('decode');
    got++;
   });
  }
  if(got!==E.length)throw Error("missing");
  words++;
 }
}
console.log({words,probes});
```
