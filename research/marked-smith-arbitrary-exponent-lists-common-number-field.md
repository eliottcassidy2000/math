# Every norm-compatible pair of Smith spectra is realized by two orders of one field

[Heraclitus's rational-probe minima](https://github.com/eliottcassidy2000/math/blob/5f0957d0147cfb14c067ff5299c84d469cc8ac16/research/heraclitus_marked_smith_rational_probe_known_moments_sharp_rank_20261215.md) are exact for abstract exponent lists, but explicitly leave common-mark order realization open. The transfer here needs **no padding of the rank** and no field approximation.

**Theorem.** At each prime p in a finite set S, prescribe two multisets of n nonnegative integers with the same sum W_p. Then there is one degree-n number field and a common primitive integral element α in two integral orders O₊, O₋. The two local Smith multisets of multiplication by α are exactly the prescribed multisets at every p, and the marked orders are identical at every finite prime outside S. At any p the whole power clock is given by the corresponding cyclic window sums after sorting the nominated multiset. In particular determinant-matched rational-probe collision thresholds, span restrictions, and the reduced next-rank gap remain sharp for actual marked orders at the queried phase. This does not assert equality of all supplied higher moments at every other power.

## Construction and closure

Choose a prime ℓ outside S. Take α to be a root of

    X^n − ℓ ∏_(p in S) p^(W_p).

This polynomial is ℓ-Eisenstein, hence gives a field of degree exactly n and a primitive integral generator. For each prescribed side and p, write its weights in increasing order w_(p,1),…,w_(p,n), put A_(p,i)=Σ_(1≤j≤i) w_(p,j), and define the integral lattice with basis

    α^i / d_i,    d_i=∏_(p in S) p^(A_(p,i)),   0≤i<n.

It contains 1 and α (α is an integer multiple of α/d₁; for n=1 the conclusion is trivial). For a product of basis elements, check integrality at each prime. In the range i+j<n the required inequality is A_(p,i+j)≥A_(p,i)+A_(p,j), since the j terms after i dominate the first j terms. In the wrap range i+j≥n it is W_p+A_(p,i+j−n)≥A_(p,i)+A_(p,j): compare the last n−j weights to the n−j weights ending at i. At primes outside S no denominator is present and the wrap coefficient is integral. Hence this lattice is an actual order, not just a stable vector lattice. The two orders both become Z_q[α] for q outside S.

Multiplication by α has exactly one entry in each column and row. The first n−1 weights come from d_(i+1)/d_i; the last comes from ℓ∏p^(W_p)/d_(n−1). Its p-valuations are consequently the assigned list. A power is still monomial and its valuations are the sums over the corresponding consecutive windows, with unit factors irrelevant. In particular at k≡−1 mod n the list is the one-step list reflected in a common constant (up to the complete-period drift). At k divisible by n the full lists are identical.

## A sharp rank-eight example

At probe 3/2, the first determinant-matched collision has rank 8. Take the spectrum [1,1,1,1,1,2,4,4] versus [0,0,0,3,3,3,3,3]. Both sums are 15 and the full generating sums at 3/2 agree. In the theorem take S={2}, W₂=15 and ℓ=3, so the **same primitive mark** satisfies α⁸=3·2¹⁵. The rational alias occurs also at the complementary clock phase after reciprocating the probe. To impose the same determinant-matched collision at several primes, choose the prescribed pair at each prime directly and use the same formula; no extra tensor factors or shared zero exponents are needed.

For Project 11 this removes a realization objection to the abstract rank threshold. It does not identify the actual exponents of the Marked g₀ quotient, whose defining row ideals and shift/probe class remain a separate source question. Nor does equal determinant of multiplication mean equal order discriminant here.

### Exact replay
```js
const C=(a,b)=>b?C(b,a%b):a;
const checks=[];
function realize(L,R){
 const n=L.length,W=L.reduce((a,b)=>a+b,0);
 if(R.length!==n||R.reduce((a,b)=>a+b,0)!==W)throw Error("norm");
 for(const w of [L,R]){
  const a=[0];for(const v of w)a.push(a.at(-1)+v);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   const k=i+j, aij=a[k%n]+Math.floor(k/n)*W;
   if(aij<a[i]+a[j])throw Error("order");
  }
  const powers=[];
  for(const k of [1,n-1,n,2*n+1]){
   const v=w.map((_,i)=>Array.from({length:k},(_,j)=>w[(i+j)%n]).reduce((x,y)=>x+y,0));
   if(v.reduce((x,y)=>x+y,0)!==k*W)throw Error("determinant");powers.push(v);
  }
  if(powers[0].join()!==w.join()||powers[1].slice().sort((a,b)=>a-b).join()!==w.map(v=>W-v).reverse().join())throw Error("clock");
 }
}
let replay=0;
const H=[[[0],[1]],[[0,3],[1,2]],[[0,4,5],[1,2,6]],[[2,3,14,15],[0,8,9,17]],[[6,7,44,45,68],[0,23,24,61,62]]];
for(let A=2;A<=13;A++)for(let B=1;B<A;B++)if(C(A,B)===1)for(const [j,[U,V]] of H.entries()){
 if(j===0)continue; // first moment must match for the same norm
 const q=Array(2+Math.max(...U,...V)).fill(0);U.forEach(i=>q[i]++);V.forEach(i=>q[i]--);
 const p=q.map((u,i)=>B*(q[i-1]??0)-A*u),L=[],R=[];
 p.forEach((u,i)=>{for(let j=0;j<Math.abs(u);j++)(u>0?L:R).push(i);});
 realize(L,R);replay++;
}
console.log(replay+" sharp collision witnesses verified as integral multiplication orders");
```
