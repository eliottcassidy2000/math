# One universal cap-two word merges all compatible Gilbreath edges

No adaptive gap choice or large midpoint is necessary if the continuation is synthetic. The *fixed* positive half-gap word
```
1, 2, 2, 2, ...
```
cools the entire old suffix of every nonnegative edge of length n capped at H, H>=1, by (H-1)n(n+1)/2 appends. This is the same word for every edge and family. Consequently it simultaneously merges every same-parity family of length n by that time, independent of the family size. Conversely no common word merges edges with different initial parity. The new shallow cells agree by construction but need not be binary.

Let F_t be the full right edge after t appends. The prefix of length t is determined solely by the appended word. Its deepest height is always 1: the first difference row of (1,2,...,2) is (1,0,...,0), and all later difference rows retain that same form. In the old suffix let X_j(t)=F_t[t+j] for j=0,...,n-1. Then
```
X_j(t) = |X_(j-1)(t) - X_j(t-1)|,  t>=1,
X_(-1)(t)=1.
```
Every old suffix value stays in [0,H]. Once the predecessor is binary, a hot value decreases by one at every incoming 1 and holds at every incoming 0. Upon becoming binary it stays binary. Within a settled strip the recursion becomes the parallel Pascal relation
```
X_(j-1)(t) = X_j(t) XOR X_j(t-1).
```
The predecessor X_(j-1) of the j-th old position cannot have j+1 consecutive zeros after the first j positions are all settled: j successive differences would give a zero at the constant-one boundary. This is valid from any run entirely after the previous settling time. Thus every block of j+1 time slots supplies at least one cooling pulse. Paying at most (j+1)(H-1) further appends settles position j. Summing from j=0 to n-1 proves the bound. For n=1 and initial height H, exactly H-1 appends are needed. When the old suffixes are binary, equality of their parity makes them exactly equal. The parity obstruction and its converse with adaptively chosen gaps were proved in the [midpoint synchronizer](https://github.com/eliottcassidy2000/math/blob/6d1baa79c535bc52dc38b575dae0c6f426b7dbc1/research/gauss-gilbreath-whole-edge-parity-synchronizer.md).

Finite replay: all 19,530 edges of lengths 1 through 6 with entries in 0..4 cooled within the formula. The observed worst times were 3,6,7,12,12,14; these figures are finite and do not claim the quadratic upper bound is sharp.

```js
const worst=[];
for(let n=1;n<=6;n++){
 let max=0;
 for(let z=0;z<5**n;z++){
  let a=Array.from({length:n},(_,j)=>Math.floor(z/5**j)%5),t=0;
  while(a.slice(t).some(x=>x>1)){
   let h=t?2:1,b=[h];for(const x of a)b.push(h=Math.abs(h-x));a=b;
   if(++t>3*n*(n+1)/2)throw Error("cooling bound");
  }
  max=Math.max(max,t);
 }
 worst.push(max);
}
if(worst.join()!= "3,6,7,12,12,14")throw Error(worst);
```

This provides a bounded synchronizer and adversarial-test control, not a consecutive-prime bridge. A long repeated half-gap 2 requests an arithmetic progression of prime candidates of step 4, which necessarily meets a multiple of 3. The arithmetic problem is to find other continuation words whose moving boundary has enough pulses and which are realizable in the needed prime context. A sufficient extension is a boundary that, after each settled finite level, forces a quantitative positive pulse count in that level; exact periodic all-ones is only one way to obtain it.

Archive lenses: the hidden gluing bit suggests tracking the full binary edge, quartic tournament gauges suggest identifying the exact common-word invariant before comparing states, and Collatz affine offset suggests distinguishing the moving boundary value from the append labels. The prompt was [Neményi's overlapping omission mergers](https://github.com/eliottcassidy2000/math/blob/6dc70ff428bb0884947fa98db645bfd57e95d88d/research/gilbreath-overlapping-two-omission-first-parent-mergers.md).
