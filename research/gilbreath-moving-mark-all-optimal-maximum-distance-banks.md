# All minimum interval banks at maximum moving-mark distance

This completes [Euler's endpoint-different size formula](https://github.com/eliottcassidy2000/math/blob/c0cd23cbe96606d4d43ff93869f6040cd61019a7/research/euler-moving-mark-maximum-fault-budget-interval-bank.md), and classifies all optimal banks, not just their size. Let n positions have any nonconstant string of labels. Let T be the internal boundaries at which labels change, and write k=|T|. A query is an edge of the complete graph on the n+1 boundaries. The bank must have cut size at least n whenever the cut is the interval of boundaries between two differently labelled positions.

* If the first and last labels agree, the union of the transition stars is the **unique** minimum bank. Its size is k(n+1)−k(k+1)/2.
* If they differ, let D=max(0,n−2k). The minimum size is Euler's star size plus D. If k≥2, **every** choice of D distinct edges from an outer boundary to a nontransition internal boundary works, and these are all the optima. The number is binomial(2(n−1−k),D).
* With a single transition at boundary t, extra edges do obey nontrivial constraints. The number of optimal banks is **C_t C_(n−t)**, where C_j is the j-th Catalan number.

In particular the actual four-gap selector has k=2,D=0 and just one optimum, without an exhaustive bank search.

## Proof

A differently labelled adjacent pair tests a singleton cut; that boundary's full star is compulsory. For any cross-label cut I let a,b count transition boundaries inside and outside, and u,w count nontransition internal boundaries inside and outside. The shore I consists only of internal boundaries, so its forced-star crossing count is a(b+2+w)+bu. If a,b≥1, the surplus above n is (a−1)(b+1)+u(b−1)+w(a−1), nonnegative.

When terminal labels agree, I cannot contain every transition while distinguishing two labels: those two marks would belong to the first and last runs. This proves the first assertion. When terminal labels differ, the cut of all internal boundaries needs n edges and the forced stars supply 2k. Accordingly, at equality every extra edge must cross that very cut. It must connect a nontransition internal boundary to one of the two outer boundaries. If D=0 the stars already suffice: when b=0 their cut size is k(2+w)≥n. If D>0, for any cross-label cut containing every transition, the count after adding the D edges is n+kw minus the number of added edges lost outside I. At most 2w such edges can be lost, because no internal boundary has more than two possible added edges. This proves arbitrary choice suffices for k≥2.

If k=1, write t for the transition. The possible excluded internal boundaries of a cross-label cut are independently a prefix of the t−1 boundaries left of t and a suffix of the n−1−t boundaries right of t. The lost-edge condition says those respective prefixes and suffixes own no more edges than their lengths. At equality D=n−2, the two complete sides each own exactly their length. On each side, scan from the outer boundary toward t and record per-vertex added-edge counts d_i in {0,1,2}. The partial sums of 1−d_i are nonnegative, returning to zero at the end. A zero step has two colors, because a one-edge vertex can choose either outer boundary; the other two step types each have one color. These two-colored Motzkin paths of length m have count C_(m+1): prepend an up step and append a down step to a Dyck path encoding where up and down Motzkin steps become UU and DD, and the two zero types become UD and DU. Removing the outer steps and grouping pairs gives the inverse. Multiply the counts of the two sides.

## Finite check

The checker enumerates the candidate extra edges and all separating cuts up to eight positions. It suffices to test all-distinct internal run labels and, separately, equal first/last run labels: the proof shows only whether the endpoints agree matters once the transition set is fixed. It checks 466 patterns and 9,661 optimal banks.

```js
const test = ()=>{
const nmax=8,C=[1];for(let n=1;n<=nmax+1;n++)C.push(C.reduce((a,x,i)=>a+x*C[n-1-i],0));
const comb=(n,k)=>{let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return Math.round(z);};
let checked=0,banks=0;for(let n=2;n<=nmax;n++)for(let m=1;m<(1<<(n-1));m++){
 let t=[];for(let v=1;v<n;v++)if((m>>(v-1))&1)t.push(v);
 const k=t.length;
 for(const same of [false,true]){
 if(same&&k<2)continue;
 // Label all nonterminal runs distinctly, then impose endpoint equality if requested.
 const lab=Array.from({length:n},(_,i)=>t.filter(v=>v<=i).length);
 if(same)for(let i=t.at(-1);i<n;i++)lab[i]=0;
 const F=[],Q=[];
 for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){
  if(t.includes(i)||t.includes(j))F.push([i,j]);
  else if((i===0)!==(j===n))Q.push([i,j]);
 }
 const D=same?0:Math.max(0,n-2*k);
 const cross=(b,i,j)=>b.filter(([v,w])=>(i<v&&v<=j)!==(i<w&&w<=j)).length;
 let ct=0;
 for(let x=0;x<(1<<Q.length);x++){
  const e=Q.filter((_,i)=>x>>i&1);if(e.length!==D)continue;
  const b=F.concat(e);let ok=true;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(lab[i]!==lab[j]&&cross(b,i,j)<n)ok=false;
  if(ok)ct++;
 }
 const pred=same||D===0?1:k>=2?comb(2*(n-1-k),D):C[t[0]]*C[n-t[0]];
 if(ct!==pred)throw Error(JSON.stringify({n,t,same,ct,pred}));checked++;banks+=ct;
 }
}return [checked,banks];
};
if(String(test())!=="466,9661")throw Error("bank count");
```

Archive parallels: [mandatory Schläfli board edges](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/research/erdos600-order62-size32-mandatory-coverage.md), [private owner counts in multiplier wheels](https://github.com/eliottcassidy2000/math/blob/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e/research/gilbreath-full-wheels-general-width-near-half-arity.md), [boundary marks and tournament converse](https://github.com/eliottcassidy2000/math/blob/d10cf4dd6a0311427b4c003cb04651655e4ebc95/research/first-42-tournament-sizing-root-converse-burnside.md). The first exhausts a physical equality budget, the second tracks an individual owner of each charge, and the third distinguishes an endpoint mark from an unmarked count. None asserts that larger prime-wheel selectors have a single moving mark.
