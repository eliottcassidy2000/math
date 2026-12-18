# Terminal residues and 110 buffers give a multiband Collatz crossing quota

On the [447 candidate periods and stated trajectory inputs](https://github.com/anotb/collatz-density/tree/main/cycles), a positive cycle whose odd sites all lie in [m,4m), with m its minimum, needs at least **122,202,285,227,694 band changes**. Below 8m the count is **119,632,981,128,022**. These are tradeoffs between range and transitions, not exclusions of any listed period.

## Exterior visits that are not 110 buffers

In the [110 low-pair and buffer decomposition](https://github.com/eliottcassidy2000/math/blob/6e810eacae2687cb22a9f8630183e685fc9b0bd3/research/heraclitus-collatz-110-return-runs-reciprocal-gap-budget.md), the only outside vertices in the displayed blocks are high buffers. Each is the image of a first-band exit, so at most e of the s outside vertices are buffers, where e counts exits. The other s−e outside vertices pay normalized reciprocal cost at most 1/2, rather than the already debited allowance 3/4−1/12=2/3. With k odd sites, h halvings, and D=h log 2−k log 3, the cycle product gives
`3mD < 3k/4 − s/4 + e/6 + 1/1000`.
If E counts all band-changing edges, e≤E/2 because each first-band exit is balanced by a different first-band entry. Use the independent [primitive terminal-residue bound](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md) s≥S0=122188716651998, giving a reciprocal ceiling linear in E.

## Count at the ends, then sum the bands

On [b,2b), the [one-cut real map](https://github.com/eliottcassidy2000/math/blob/77620f366456995418f293ae616bf219ba478200/research/collatz-one-cut-dyadic-itinerary-population-budget.md) has at most r+1 intervals of constant r-step word. Its terminal image intervals are disjoint. For a fixed word, the possible odd seed integers form one residue class with increment 2^(A+1), A the word's total halving count; terminal points in that class have spacing 2·3^r. Since the seed increment is a power of two, one out of every three seeds is divisible by 3 and cannot occur in a positive odd Collatz cycle. Of the remaining points, every block of three spacings contains at most two occupied sites. More precisely an interval of length L holds fewer than 4/3+L/(3·3^r) such sites: the densest successive gaps alternate one and two of the basic spacings, giving the bound with the even-cardinality case starting with the shorter gap. This is a safe version of the marked terminal-count bound.

In the first w dyadic bands the combined widths are (2^w−1)m. A band site not surviving r steps traces forward to an exit in ≤r positions; globally at most rE sites are so lost. Thus
`k < rE + 4w(r+1)/3 + (2^w−1)m/(3·3^r)`.
Substitute the reciprocal ceiling and rearrange the linear inequality for E. If w=2 the band-change count is even.

## Exact table replay

Use the [pinned 447-row CSV](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/lengths.csv) as csv. The 70-term atanh expansions and positive geometric tails enclose the logarithms as in the [original period-table replay](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md).

```js
const S=10n**65n,S0=122188716651998n;
function I(d){
 let l=0n;for(let j=0n;j<70n;j++)l+=2n*S/((2n*j+1n)*d**(2n*j+1n));
 let v=141n*d**139n*(d*d-1n);
 return [l,l+70n+(2n*S+v-1n)/v]
}
const [a]=I(3n),[,b]=I(2n);let best=Array(4).fill(10n**30n), rows=0;
for(const row of csv.trim().split(/\r?\n/).slice(1)){
 let [N,k,h]=row.split(",").map(BigInt),L=h*a-k*b;
 if(L<=0n)throw Error("insufficient logarithm precision");
 let out=[];
 for(let w of [2n,3n,4n,8n]){
  let z=0n,B=(1n<<w)-1n,A=9000n*k-3000n*S0+12n;
  for(let r=1n;r<=90n;r++){
   let Q=36000n*L*3n**(r+1n);
   let num=(3n*k-4n*w*(r+1n))*Q-3n*B*A*S;
   let den=3n*(r*Q+1000n*B*S);
   if(num>=0n){let x=num/den+1n;if(w===2n&&x%2n)x++;if(x>z)z=x;}
  }
  out.push(z)
 }
 best=best.map((x,i)=>out[i]<x?out[i]:x);rows++;
}
if(rows!==447||best.join()!=="122202285227694,119632981128022,117206288061343,109151539486693")
 throw Error("unexpected census")
```

The improved count is for true band-changing edges, not merely distinct high sites. It supersedes the narrower-range numerical quotas in the [shared gap-width test](https://github.com/eliottcassidy2000/math/blob/583073709b6c447bf9d229cec46e2ae3d90dea4f/research/collatz-ordered-gap-ratio-multiband-crossing-quota.md) without changing its gap-lattice statement.
