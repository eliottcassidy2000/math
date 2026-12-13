# Fault-tolerant parity guards: the exact weighted Pascal recursion

2026-12-13. Extends the
[one-contradiction parity guard](https://github.com/eliottcassidy2000/math/commit/ae6f94d705a0ba7fbc0b485aa21986b3bf5bedac).
This is a minimum guard over the parity model, not the full
integer dynamics or a claim about the distribution of prime gaps.

Let C(P,H) be the binary evaluations of the first H digit monomials on
P=2^m positions, a basis also given by the first H Newton columns.
Distinguish one trustworthy odd pin s. Each other physical read is a
promised zero; it may be wrong. A guard tolerates e bad zero reads if and
only if every f in C(P,H) with f(s)=1 takes value 1 on at least k=e+1
of its marked physical sites. Reads at the same code position can be
distinct physical sites; do not count one physical site twice.

## Weighted theorem

At each code position store a sorted list of costs of available physical
read sites. Selecting q of them costs the sum of the q cheapest. Translate
s to position zero by XOR (the code is invariant because translation only
introduces submonomials). For P=1, any valid f is 1 at the marked position:
take its k cheapest possible reads, or declare the cost infinite.
At k<=0 the cost is zero.

* If H<=P/2 the two halves have exactly equal words. Merge the two lists
  at each paired position and recur with (P/2,H,k).
* If H>P/2 write f(x,b)=a(x)+b g(x), where a is arbitrary and
  g belongs to C(P/2,H-P/2). The pin is a(0)=1. At the special pair
  choose A reads on b=0 and B on b=1. The case g=0 forces A+B>=k.
  At any other pair, g(x)=0 allows a choice making both values zero,
  while g(x)=1 forces one value 1, with the minimizing choice paying
  the smaller of the two counts. Thus if the two counts differ, the
  surplus cannot help, and can be dropped. The i-th available paired
  read costs the sum of the i-th cheapest elements on the two sides.
  Build those lists on x!=0, and put an empty list at x=0.
  If g(0)=1, the minimum discrepancy on the special pair is exactly A.
  Recur on the paired lists with (P/2,H-P/2,max(0,k-A)).
  Minimize over A, adding the costs of A reads at the pin position and
  B=max(0,k-A) at its partner. Missing reads have infinite cost.

A traversal with memoized required quota gives a polynomial-time algorithm
for explicitly listed physical reads. At each recursion level the lists
are independent of the current quota and can be built once. The proof
also constructs a minimum guard: backtrack the list picks, unmerging
an equal-half read or expanding a paired read into both members.
Costs are nonnegative.

## Unit-cost formula (one descent)

With R equally priced physical reads at each other position and S
available additional reads at the distinguished position, write
F(P,H,k;R,S). For k<=S, F=k (and F=0 for k<=0). Otherwise at P=1 the
cost is infinite. At lower-half cutoff H<=P/2,
F=F(P/2,H,k;2R,S+R). At upper-half cutoff H>P/2, it is infinite if
k>S+R, else

    F(P,H,k;R,S) = k + 2 F(P/2,H-P/2,k-S;R,0).

To minimize unit cost, choose as many reads at the distinguished position
as possible: the cost of the special pair is k and the remaining quota
decreases monotonically with A. This proves the stated single descent.
For one read per other position on P=8 with H=3, 0,1,2 wrong-zero
tolerance takes exactly 1,4,7 marks, respectively; 3 wrong zeros cannot be
tolerated. A canonical minimum for one wrong zero is {1,2,3,4}, taking the
first eligible representative of each effective residue modulo 4.
Those four reads hit any possible support with value 1 at 0 at least twice.
For P=8,H=5, one wrong zero already makes every guard impossible
(the code contains the indicator of matching the low two bits, with
support just {0,4}).

## Finite replay of the count formula

~~~js
function F(P,H,k,R=1,S=0) {
  if(k<=0)return 0;
  if(k<=S)return k;
  if(P===1)return Infinity;
  const M=P/2;
  if(H<=M)return F(M,H,k,2*R,S+R);
  if(k>S+R)return Infinity;
  return k+2*F(M,H-M,k-S,R,0);
}
for(const P of [1,2,4,8])for(let H=1;H<=P;H++){
  const W=[];
  for(let c=1;c<2**H;c+=2){
    let w=1;
    for(let x=1;x<P;x++){
      let b=0;for(let j=0;j<H;j++)if((j&x)===j)b^=(c>>j)&1;
      w+=b<<x;
    }
    W.push(w);
  }
  for(const R of [1,2])for(const S of [0,1,2])for(let k=1;k<=4;k++){
    let opt=Infinity;
    function scan(i,z,t){
      if(t>=opt)return;
      if(i===P){
        if(W.every(w=>z.reduce((v,c,j)=>v+((w>>j)&1)*c,0)>=k))opt=t;
        return;
      }
      for(let j=0;j<=(i?R:S);j++)scan(i+1,z.concat(j),t+j);
    }
    scan(0,[],0);if(opt!==F(P,H,k,R,S))throw Error("disagreement");
  }
}
~~~
