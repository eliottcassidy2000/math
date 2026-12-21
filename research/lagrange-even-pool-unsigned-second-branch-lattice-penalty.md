# An unsigned second-branch penalty: the even query lattice survives feedback

In [the first-branch concept](https://github.com/eliottcassidy2000/abstract-structures/blob/338e31791a5bf441ee9b6c4d7ddac514b2fa7159/concepts/curvature-and-duality/even-pool-adaptive-first-branch-prime-families.md), even pools force an unbalanced first split for n≡2 mod 4. There is a distinct *second-branch* obstruction with only the name to recover. It goes beyond the first split for actual sizes, including 74 names with five allowed lies and 21 reads. It does not assume fixed queries, restrict which even pool is available, or impose a physical-copy cap.

Let q be the depth, e≥1 the lie budget, r=q−2, and write S_e(q)=sum through e of binom(q,j). Define A=binom(r,e), B=binom(r,e−1), assuming both positive, and g=gcd(A,B). If A/g and B/g are both odd, every successful tree requires

    2^q − n S_e(q) ≥ 2 binom(q−1,e) + 4g.

### Proof

Force the first answer that puts a≥n/2+1 labels at discrepancy zero and b=n−a at discrepancy one. Both a,b are even because the first pool is even and the answer can select either shore. The first-branch weight with q−1 remaining questions is

    W = a S_e(q−1) + b S_(e−1)(q−1)
      ≥ n S_e(q)/2 + binom(q−1,e).

Whatever even query is asked next, its yes pool meets the two discrepancy classes in c,d names. Put x=c−a/2 and y=d−b/2. Then x,y are integers with x+y odd: c+d is even while (a+b)/2 is odd. The two children are at weights

    W_yes = W/2 + A x + B y,
    W_no  = W/2 − A x − B y.

This follows by assigning a matching response the lower discrepancy and a disagreeing response one more. It is valid even for e=1, where a second discrepancy is discarded. Since A/g and B/g are odd, (A x+B y)/g is odd. One child therefore needs at least W/2+g transcripts in its 2^(q−2) slots. Combining the inequalities proves the claim.

The lattice condition is equivalent to A and B having equal 2-adic valuation. As A/B=(q−1−e)/e, it is also equivalent to v2(q−1−e)=v2(e). The g term is the smallest possible penalty in the unbounded integer half-split lattice; physical and class-size constraints need not realize that penalty.

### Exact witnesses beyond the first-branch bound

Here D=2^q−n S_e(q). The middle inequality is the old necessary bound; the right inequality is the new one.

| Names n | Lies e | Reads q | First-branch minimum D | Actual D | Second-branch minimum D |
|---:|---:|---:|---:|---:|---:|
|74|5|21|31,008|32,848|46,512|
|102,926|2|25|552|556|644|
|438|8|33|21,036,600|27,890,444|31,554,900|
|10|14|37|7,592,594,400|8,423,936,512|8,436,216,000|

For 74 names, the heaviest first branch needs at least 1,047,656 continuations in 1,048,576 slots, so that test alone does not detect failure. A second-branch shift of at least 3,876 forces one quarter-tree to need at least 527,704 slots, exceeding its 524,288. These examples establish impossibility at the given depth, not upper bounds one deeper.

The [fourteen-name result](https://github.com/eliottcassidy2000/math/blob/e7561da2a5bed69d64d120ec286cd5c0c55db5df/research/euler-even-pool-fourteen-one-lie-adaptive-gap.md) uses paired signed hypotheses. Its eight-read lower bound already follows analytically from the signed inequality in the concept card: after two reads at least eight names give one clean orientation, and the six remaining names give two one-lie orientations, requiring 8·7+12=68 continuations in 64 slots. That signed calculation is not the unsigned two-class lattice above.

~~~js
const C=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;
 for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const [n,e,q] of [[74,5,21],[102926,2,25],[438,8,33],[10,14,37]]){
 const A=C(q-2,e),B=C(q-2,e-1),g=gcd(A,B);
 const S=Array.from({length:e+1},(_,j)=>C(q,j)).reduce((a,b)=>a+b);
 const D=(1n<<BigInt(q))-BigInt(n)*S, low=2n*(A+B);
 if(n%4!==2 || A/g%2n!==1n || B/g%2n!==1n || D<low || D>=low+4n*g)
   throw Error("witness fails");
}
~~~
