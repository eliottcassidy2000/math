# For every fixed omission count, one reservoir eventually wins

Extend the [zero-to-three omission census](complete_layer_parity_sharp_bias_read_and_dense_shells_erdos_20261212.md) and Parmenides's four-omission result. Let n ports be partitioned into r nonempty complete layers. Omit exactly h ports and demand each layer have an odd active count. Write b=n−r+1 and assume the sample parity is feasible. For **every fixed h>=1**, there is a bound depending only on h such that for all b above it, the unique optimal width pattern, up to order, is
```
(1,...,1,b).
```
It succeeds on exactly binomial(b,h) omission sets. The theorem is uniform in r, including r growing arbitrarily with b. It is not an independence statement and does not cover h growing with b.

## Set up the excess ledger

Singletons cannot be omitted. Each non-singleton layer of width a spends a−1 excess ports, and total excess is b−1. In particular all the non-singleton widths together sum to at most 2b. A successful omission count in an odd layer is even; in an even layer it is odd. At most h even layers can occur in any design with nonzero success.

The case h=1 is immediate: exactly one even layer can be present, and the successful count is its width, at most b, attained only by the reservoir. Assume h>=2.

## Near the reservoir

Let the largest layer have width M=b−s and suppose 0<s<=epsilon b, with epsilon small depending only on h. The other non-singleton widths sum to at most 2s. If any outside layer is even, every successful omission set has at least one outside port. Even dropping all other parity conditions bounds its count by O_h(s b^(h−1)), strictly below the reservoir for sufficiently small epsilon.

If every outside layer is odd, an omission set not entirely within M must use at least two outside ports. The total count is at most
```
binomial(M,h) + O_h(s² b^(h−2)).
```
But binomial(b,h)−binomial(M,h) is at least const_h s b^(h−1) by summing successive differences, since M>=b/2 and b is large. The reservoir wins strictly again by the same small-epsilon choice.

## Far from the reservoir

Now no layer is wider than (1−epsilon)b. Call a non-singleton layer small if its width is <delta b, where delta>0 will depend on h and epsilon but not on r. A successful omission set using any small even layer is counted at most O_h(delta b^h): those layers are at most h in number, and after choosing a port from them the rest is chosen from at most 2b ports. A set using a small odd layer must take two from one such layer. There are at most delta b² within-layer pairs across all small odd layers, so these sets also number O_h(delta b^h). This controls a diffuse sea of tiny layers without assuming there are finitely many of them.

The large layers together have width L<=b−1+O(1/delta), since there are only O(1/delta) of them. If L<=(1−epsilon/2)b, even all h-subsets of their union fall short of the reservoir by Omega_h,epsilon(b^h). Otherwise partition the large layers into two groups A,B with total widths at least epsilon b/4 on each side. For example take whole layers until A first reaches epsilon b/4; the largest-layer bound gives A<=(1−3epsilon/4)b, and the assumed L gives the bound on B. Every successful omission set must then have one fixed parity for the number taken from A, because the per-layer parities fix the group parity. Among the two allocations "zero from A" and "one from A" at least one is inadmissible. Each allocation contains Omega_h,epsilon(b^h) h-subsets, so the large-only success count falls short of binomial(L,h) by that amount. Choose delta small enough to absorb the small-layer contribution, then b large enough to absorb the O_h,delta(b^(h−1)) from the difference between L and b. This proves the strict comparison in the remaining regime.

## Evidence for a much sharper threshold

The test below compares all width partitions up to excess b=44 for h=5,...,10 (1,128,869 profiles); it records exceptions with any cap on the number of layers. In this range the reservoir is unique for every admissible b>2h. The last observed exceptions are b=2h (a tie) when h is odd and b=2h−1 when h is even. There is a simple reason 2h is unavoidable as a possible threshold: the legal competitor (2,b−1), when two layers are available, has count 2 binomial(b−1,h−1), exactly 2h/b times the reservoir's count. **The all-h sharp conjecture b>2h is not proved here.** The theorem proves the all-h eventual result without needing a separate parity classification for each shell.

This describes dense fixed-size probes on complete layers, not a general theorem on all incomplete layered matrices.
```js
const N=44,H=10,B=Array.from({length:N+2},(_,n)=>Array.from({length:H+1},(_,k)=>+(k===0)));
for(let n=1;n<B.length;n++)for(let k=1;k<=H;k++)B[n][k]=B[n-1][k]+B[n-1][k-1];
let total=0,exceptions={};
for(let h=5;h<=H;h++){
 const bad=[];
 for(let b=h+1;b<=N;b+=2){
  const best=Array(b).fill(-1),wins=Array.from({length:b},()=>[]);
  function gen(left,cap,A,p){
   if(!left){
    const r=A.length,v=p[h];
    if(v>best[r]){best[r]=v;wins[r]=[];}
    if(v===best[r])wins[r].push(A.join(","));total++;return;
   }
   for(let x=Math.min(left,cap);x>=1;x--){
    const width=x+1,Q=Array(h+1).fill(0);
    for(let j=(width+1)%2;j<=Math.min(h,width);j+=2)for(let k=0;k+j<=h;k++)Q[j+k]+=B[width][j]*p[k];
    gen(left-x,x,A.concat(width),Q);
   }
  }
  gen(b-1,b-1,[],[1,...Array(h).fill(0)]);
  let winners=[String(b)],v=best[1],cases=[];
  for(let r=2;r<b;r++){
   if(best[r]>v){v=best[r];winners=wins[r].slice();}
   else if(best[r]===v)winners=winners.concat(wins[r]);
   if(winners.some(x=>x!==String(b)))cases.push([r,v,winners]);
  }
  if(cases.length)bad.push({b,earliest:cases[0],saturated:cases.at(-1)});
 }
 exceptions[h]=bad;
}
console.log({total,exceptions});
```
