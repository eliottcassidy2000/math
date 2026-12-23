# Dyadic Chan–Pak greedy increasing-gap compiler

2026-12-23. Extend [Euler's quadratic common-width compiler](https://github.com/eliottcassidy2000/math/commit/913ace4f65c500ab87cc45862c6cf4173c5e8239) and [Kaczynski's common-width loop bank](https://github.com/eliottcassidy2000/math/commit/7ffa21afbd5a04fa562d8a490b3a49d3901de1ef). This is a positive-word construction: no inverse, signed difference, or hypothetical two-loop coverage is used.

The zero-ended marked binary shore state is (p,u) with p=B_integer/2 and u=Q-p. Its admissible append operations are A=(append 0): (2p,u) and B=(append 10): (4p+1,u-p). Work modulo N=2^a with a>=1. Prefix 10 has p=1, u=0.

## One odd register, no intermediate reset

Keep p odd throughout the bit-writing stage. For j=0,...,a-1 in increasing order, either do nothing or append A^j B. This changes u by -2^j p (where p is the odd register at the beginning of the move), exactly toggles bit j modulo 2^(j+1), and leaves all lower bits unchanged. The new p=2^(j+2)p+1 is odd again. Choose the move iff bit j is currently wrong. In contrast to the earlier loop construction, p need not return to zero until all bits are written. This is a Hensel-type triangular word decoder, with every step a literal positive append.

The map from subsets J of {0,...,a-1} to final u mod 2^a is a bijection: the first differing selected index has identical prior p and toggles its bit, while later selected indices cannot modify that bit. This also proves the exact width distribution within this compiler:
    w_J = 2 + a + sum_(j in J)(j+2)
after appending a zeros to reset p. Its maximum is (a²+5a+4)/2, and its generating polynomial is
    z^(a+2) product_(j=0)^(a-1)(1+z^(j+2)).
Thus a uniform desired u has mean reset-width (a²+7a+8)/4 and variance a(2a²+9a+13)/24. The distribution is not a claim of global minimum-width optimality outside the monotone-gap family.

After resetting p to zero, append the (a+1)-bit word of integer value 2p_target. It realizes the target p and has some known increment in u independent of the initial u; precompensate that increment at the bit-writing stage. At the zero-p reset, insert arbitrary extra zeros to pad all these words to any common desired width.

**Conclusion.** Every marked pair mod 2^a is attained at EVERY exact width
    m >= (a²+7a+6)/2.
For Hamilton-count residue alone, keep the fixed partner 110 and end the variable shore at p=0: H=11+10u+24p covers every odd residue mod 2^(a+1) at EVERY width m >= (a²+5a+4)/2. For the trivial width-two starting prefix, if necessary insert one extra zero to ensure strong width>=3; the bounds above are already >=5 for a>=1. These reduce the leading quadratic width coefficient from 2 to 1/2. They are modular, not an exact integer-count realization theorem.

For example a=16, the full marked-pair width bound is 187 instead of 611. The Hamilton-only width bound is 170. The average unpadded width for reset u is 94. (Average uses the uniform residue law, not uniform actual Hamilton counts.)

## Exact replay

All 65,534 subset-addresses for a=1..15 were exhaustively checked for the bijection and worst reset width.
```js
let count=0;
for(let a=1;a<=15;a++){
 let N=2**a,seen=new Uint8Array(N),max=0;
 for(let J=0;J<N;J++){
   let p=1,u=0,w=2;
   for(let j=0;j<a;j++)if(J>>j&1){
     p=p*2**j%N;u=(u-p+N)%N;p=(4*p+1)%N;w+=j+2;
   }
   if(seen[u])throw Error("collision");
   seen[u]=1;max=Math.max(max,w+a);count++;
 }
 if(max!==2+a*(a-1)/2+3*a)throw Error("width");
}
console.log(count); // 65534
```
The physical full-word sequence can be built directly from the selected j by appending 0^j10, then padding at the final reset and appending the target suffix.

## Independent short-loop evidence (NOT an all-a theorem)

At dyadic N=2^a let W(p)=p-Q(2p)=sum over pairs of set bits i>j of 2^max(0,i-j-2). A return-loop bank obtained by appending a zeros from arbitrary padded digits contains -W(p) and -W(p)-p (the latter appends 10 before resetting). For a<=22 I computed the union of those two increment sets exactly; every such union has more than N/2 distinct residues (so its sumset with itself is all residues). At a=22 its relative size is 0.5360629558563232. The leading-order linear width of two short loops remains unproved uniformly; it is not needed for the monotone-gap bound. The exact recurrence is W(2^i+r)=W(r)+floor(rev_i(r)/2)+bit_(i-1)(r), where rev_i reverses the i-bit low word. This permits O(2^a) enumeration rather than scanning every pair per address.

Archive joins: [September power-shell triangular carry decoder](https://github.com/eliottcassidy2000/math/commit/8b5088d66e0548820f84d6ec6c14290abd71ee45) retains the exact valuation rather than merely a prime-power label; [July depth-free mod-2 coin clock](https://github.com/eliottcassidy2000/math/commit/659f6e3680d5b721a25bae4aa8ed9c7d100f3e02) distinguishes the parity reset from the geometric time budget; and [July minimal dyadic owner-clock bank](https://github.com/eliottcassidy2000/math/commit/50fa85b78c7944c00dd1082066ae035c2b55cae6) motivates independently pricing the subset of actual named read/append times, not the nominal maximum window. These are mechanisms, not proofs of equivalence with LRC or Collatz.
