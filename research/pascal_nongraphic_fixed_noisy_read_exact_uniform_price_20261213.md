# A nongraphic Pascal clock beats repetition: exact fixed noisy-read costs

The [mixed binary parity triangle](https://github.com/eliottcassidy2000/math/commit/3293ffd610882ba732a9f3c7c277a9be7d3796a3) gains by **adapting** when lies occur. A different phenomenon is possible even for a fixed bank in the [nongraphic prime-field Pascal regime](https://github.com/eliottcassidy2000/math/commit/c883e63832aea79326ca00ac73e06f7c7d25ad58): the best bank itself can beat repeating an optimal noiseless bank. Here are exact unit-price formulas for a family at every prime and every error budget.

## Problem and formula

Fix prime p, period P=p², and cutoff H=tp+1 with 1≤t≤p−1. Recover the field symbol f(0,0) in the linear Pascal code from optional repeated reads of every **other** physical coordinate. Queries are fixed before replies arrive. To tolerate e arbitrary false replies, each difference tape f with f(0,0) nonzero must be nonzero on at least k=2e+1 of the selected reads, counted with multiplicity. This distance condition is necessary by overlapping error balls and sufficient by nearest feasible decoding of the target symbol. Write d=p−1 and v=p−t. For b=0,…,d−1 put

    a_b = max(0, ceil((k−max(0,b−t+1))/v)),
    h_b = max(0, k−(d−t)a_b−max(0,b−t)).

Then the exact fixed-bank cost is

    min_b [d a_b+b+h_b+t ceil(h_b/v)].

In the first nongraphic lane H=p+1 it simplifies to

    k+ceil(k/(p−1))
      +ceil(max(0,k−(p−2)ceil(k/(p−1)))/(p−1)).

For p=3,H=4, five required disagreements (two lies) cost **9 reads**, versus ten from repeating the noiseless optimum. For k=2e+1 the exact answer in this example is 2e+2+ceil(3e/2).

## Proof

Use high digit b′ as the lane argument. Then f_x(b′)=a₀(x)+…+a_(t−1)(x)b′^(t−1)+γ b′^t, with common constant γ across all p lanes. Normalize the chosen pin value to 1; scaling leaves supports unchanged. Keep read counts on the p−1 unpinned sites of the marked lane. If their total is s, when γ=0 an adversary can hide the t−1 largest counts as roots, and set all other lanes to zero. When γ≠0, the worst case over γ hides the t largest: choose those t distinct nonpin roots and scale their product to have value one at the pin. For every fixed nonzero γ the ordinary lanes have the same optimization, so it is valid to use that worst γ for the marked lane.

For a given total s=d a+b, with 0≤b<d, balance the marked-lane counts to a or a+1. This simultaneously maximizes both sums of the smallest counts (a transfer from a larger to a smaller count never decreases either). The guaranteed marked-lane counts in the two cases are v a+max(0,b−t+1) and (d−t)a+max(0,b−t). The first must already be at least k. The second leaves a residual quota h.

On an ordinary lane with γ≠0 the adversary hides its t largest counts (choose the roots and prescribed leading coefficient), leaving the smallest v. To guarantee j there costs exactly j+t ceil(j/v): balance the smallest v counts and set the t largest to their maximum. Splitting the residual among several lanes cannot cost less, by subadditivity of the ceiling under combining demands, and one lane realizes the total. For any fixed b, increasing a by one costs d and reduces h by at most d−t=v−1. This can save at most (v−1)+t=d on the ordinary side, so take the minimum allowed a, namely a_b. This proves the formula.

For t=1 another derivation gives the simplified expression. With marked maximum count u, choose marked total s≤(p−1)u and s≥k. The ordinary deficit is max(0,k−s+u). At fixed u choose s=min((p−1)u,k+u). The cost is then k+u+ceil(max(0,k−(p−2)u)/(p−1)). Its value is nondecreasing in u, because an increment of one decreases the last ceiling by at most one. Take u=ceil(k/(p−1)).

## Graphic contrast

For an oriented graph-cut code with one unread target edge, every separating vertex cut must have at least k bought crossing reads. With repeats, these reads are a multigraph of capacities. By max flow/min cut this is equivalent to k paths between the target endpoints, edge-disjoint as *copies*. Every path costs at least the cheapest noiseless path; repeating that path k times attains equality. Thus the observed strict saving is a nongraphic effect, not a different repetition strategy on the earlier binary triangle. At t=p−1, which is graphic, our formula reduces to (2p−1)k as expected. The formula and contrast concern linear clocks, not a noisy primality test or a conditional prime realization.

## Replay

The code checks both closed endpoint formulas and enumerates all ternary rivals and small fixed banks independently.

```js
function F(p,t,k){
 const d=p-1,v=p-t,plus=x=>Math.max(0,x);
 let out=Infinity;
 for(let b=0;b<d;b++){
  const a=plus(Math.ceil((k-plus(b-t+1))/v));
  const h=plus(k-(d-t)*a-plus(b-t));
  out=Math.min(out,d*a+b+h+t*Math.ceil(h/v));
 }
 return out;
}
for(const p of [3,5,7,11])for(let k=1;k<=99;k++){
 const d=p-1, a=Math.ceil(k/d);
 const expected=k+a+Math.ceil(Math.max(0,k-(d-1)*a)/d);
 if(F(p,1,k)!==expected||F(p,p-1,k)!==(2*p-1)*k)throw Error("endpoint formula");
}
for(const t of [1,2]){
 const p=3,P=9,H=t*p+1,S=new Set();
 for(let c=0;c<p**(H-1);c++){
  let mask=0;
  for(let x=0;x<P;x++){
   let f=1,w=c;
   for(let j=1;j<H;j++){f+=(w%p)*(x%p)**(j%p)*Math.floor(x/p)**Math.floor(j/p);w=Math.floor(w/p);}
   if(f%p)mask|=1<<x;
  }
  S.add(mask);
 }
 const supports=[...S].map(m=>Array.from({length:8},(_,i)=>i+1).filter(i=>m>>i&1));
 for(let k=1;k<=3;k++){
  const expected=F(p,t,k),counts=Array(9).fill(0);
  function exists(i,budget){
   if(i===9)return supports.every(A=>A.reduce((s,j)=>s+counts[j],0)>=k);
   for(let v=0;v<=Math.min(k,budget);v++){counts[i]=v;if(exists(i+1,budget-v))return true;}
   return false;
  }
  if(exists(1,expected-1)||!exists(1,expected))throw Error("direct repeated-read count");
 }
}

```
