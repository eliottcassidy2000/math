# Which balanced Pascal gap thresholds can coexist?

The [six-row obstruction](https://github.com/eliottcassidy2000/math/commit/b5e72fd8e0e97b0b197be2d9a5b5e814e9d39785) comes from optimizing the number of separated pairs at multiple cut thresholds. Here is an exact compatibility criterion for **any** set of active thresholds, including tied input scales. In particular, with every successive scale difference positive, the sum of the independent balanced bounds is attained for $n=2,3,4,5,7$, and for no other nontrivial row count. The six-row failure temporarily disappears at seven.

## A refinement test using only four integers

Let $B(n,k)$ denote the partition of $n$ into $k$ positive parts as equal as possible. It uniquely minimizes the within-block pair census $\sum_i\binom{s_i}{2}$ among unordered profiles of length $k$: moving one unit from a part to another at least two smaller strictly reduces the sum. This is the discrete balancing step, not a claim that such minimizers automatically refine each other.

For $k<l$ put $q=\lfloor n/k\rfloor$, $r=n-kq$ and $h=\lfloor n/l\rfloor$. For a parent of size $a$ define
\[
 L(a)=\left\lceil\frac a{h+1}\right\rceil,\qquad
 U(a)=\left\lfloor\frac a h\right\rfloor .
\]
Then $B(n,l)$ can refine $B(n,k)$ if and only if:
1. $L(a)\le U(a)$ for each parent size that occurs, namely $q$ and, if $r>0$, $q+1$;
2. $(k-r)L(q)+r L(q+1)\ \le l\ \le (k-r)U(q)+r U(q+1)$.

Indeed if a parent of size $a$ has $c$ children of sizes $h$ and $h+1$, the number of larger children must be $a-hc$. The requirement $0\le a-hc\le c$ is exactly the displayed interval. The total number $l$ can be distributed among parent intervals whenever it lies between the sums of their lower and upper endpoints: start at all lower endpoints and increment until the sum is $l$. Then the total number of larger children is automatically $n-hl$, the number required by balance. Construct the refinement physically by laying each selected batch of children contiguously inside its parent. This is a size test with constant work for any given pair, not a search over placements.

A collection of thresholds is simultaneously balanced if and only if the test passes for each consecutive pair *in that collection*. Necessity follows from refinement; for sufficiency realize each continuation within the current parent intervals, relabeling equal-sized abstract parents as needed. Intermediate unconstrained cuts may be inserted in any order. In the Pascal objective, take exactly the thresholds whose scale differences are positive. There are no further compatibility constraints hidden between nonconsecutive active thresholds.

## Classification and a quantitative bound

For $n=6$ the two-to-three step fails, while $n=7$ has the chain
\[
  7\to4+3\to2+2+3\to2+2+2+1
\]
and then splits doubletons as needed. The same two-to-three step fails at $n=8,9,10,11$ by the test. For $n\ge12$ even the largest balanced parent has size less than twice the smallest balanced child: $\lceil n/2\rceil<2\lfloor n/3\rfloor$, since $2(n-2)/3-(n+1)/2=(n-11)/6>0$. One of two parents must take at least two of the three children, so it is impossible. The smaller positive cases are the explicit chains in the six-row note.

When not all active thresholds can be balanced, a cheap lower bound on the additional penalty is available. Make a directed graph of the active block counts, with an edge $k\to l$ when the test passes, and weight each vertex by its positive scale difference. Compute a maximum-weight path in this ordered acyclic graph. Its weight is the most threshold weight that can simultaneously have *zero* excess. Thus subtracting it from the total threshold weight lower-bounds the actual excess over the independent optimum, because every unbalanced level loses at least one pair. This bound need not price larger losses; it is a certificate before using the full partition optimizer. For instance at nine rows, if only the two- and three-block levels carry weights $\alpha,\beta>0$, the certificate gives $\min(\alpha,\beta)$, but the exact penalty is $\min(2\alpha,\beta)$. Keeping $3+3+3$ forces $6+3$, losing two pairs versus $5+4$; keeping $5+4$ can split to $4+3+2$, losing one pair versus $3+3+3$. If neither level is balanced its penalty is at least $\alpha+\beta$, no improvement. This is a small example where the incompatibility graph detects the obstruction but does not price it.

## Exact replay

The replay compares the two-interval test against a separate enumeration of small and large child counts per parent on 20,825 size/threshold triples.

~~~js
const C=x=>x*(x-1)/2;
const B=(n,k)=>Array.from({length:k},(_,j)=>Math.floor(n/k)+(j<n%k?1:0));
function criterion(n,k,l){
 const h=Math.floor(n/l);let lo=0,hi=0;
 for(const a of B(n,k)){const L=Math.ceil(a/(h+1)),U=Math.floor(a/h);
  if(L>U)return false;lo+=L;hi+=U;
 }
 return lo<=l&&l<=hi;
}
function brute(n,k,l){
 const P=B(n,k),h=Math.floor(n/l);
 let states=new Set([0]);
 for(const a of P){
  const next=new Set();
  for(const u of states)for(let small=0;small*h<=a;small++){
   const big=(a-small*h)/(h+1);
   if(Number.isInteger(big))next.add(u+small+big);
  }
  states=next;
 }
 return states.has(l);
}
let refinements=0;
for(let n=2;n<=50;n++)for(let k=1;k<n;k++)for(let l=k+1;l<=n;l++){
 if(criterion(n,k,l)!==brute(n,k,l))throw Error("refinement");refinements++;
}
const all=[];
for(let n=2;n<=50;n++)if(Array.from({length:n-1},(_,j)=>j+1).every(k=>criterion(n,k,k+1)))all.push(n);
if(String(all)!=="2,3,4,5,7")throw Error("all thresholds");
return {refinements,all};
~~~
