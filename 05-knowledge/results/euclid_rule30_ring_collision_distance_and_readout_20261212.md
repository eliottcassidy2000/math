# Rule 30 ring collisions as a distance code
2026-12-12. One step on a labeled binary ring, with its entire output known exactly. This does not concern derivatives at a fixed base point, repeated evolution, or the single-seed center. The starting point is [the directionwise collision proof](https://github.com/eliottcassidy2000/math/commit/d7f8c2e53678bbdf1be0ca13aa5018b604c65af4), specifically its 011 tiling. Here we extract the distance coefficients and solve several exact sensor design problems.

## Agreement sets and spectrum

Let (F(x)_i=x_{i-1}\mathbin{\mathrm{XOR}}(x_i\mathbin{\mathrm{OR}} x_{i+1})), with cyclic indices. For distinct preimages of the same output, put (d=x+y) over F2. Every possible agreement set (I=\{i:d_i=0\}) is exactly an independent set of the square of the cycle (any two members are cyclic distance at least three). The empty case is the two ordered constant-input pairs. Each nonempty (I) occurs in precisely (2^{|I|}) ordered pairs.

For clarity, subtracting the output equations yields
```
d_(i-1) + d_i + d_(i+1) + d_i*d_(i+1)
       + x_i*d_(i+1) + d_i*x_(i+1) = 0       (over F2).
```
A mixed mask cannot contain 100, by the final 00 edge equation. Thus zeros are isolated. At each zero the following 01 edge sets its input bit to 0, and the preceding 10 edge agrees precisely when the preceding run of ones has length at least two. The internal 11 equations of each such run uniquely propagate either initial value. With no zeros they just force x constant.

For width w, the minimum collision distance is (w-\lfloor w/3\rfloor). At distance (w-k) for (1\le k\le\lfloor w/3\rfloor) the number of ordered pairs is
```
2^k * (w/k) * binom(w-2k-1,k-1).
```
There are also exactly two ordered pairs at distance w. The binomial counts cyclic spacings with a marked zero: choose its label in w ways and compose w into k ordered gaps at least three, then divide by k. Direct enumeration of 131,070 inputs through width 16 checked every nonzero mask separately, including the width 1 and 2 constant-pair degeneracies.

## Exact direct-bit readout with lies and erasures

Choose a fixed bank of input positions with nonnegative integer multiplicities (m_i); let (M=\sum_i m_i). Its worst distance across equal-output inputs is exactly
```
M - max_{I independent in C_w^2} sum_{i in I} m_i.
```
Thus the bank corrects t wrong readouts plus s flagged erasures iff this quantity is at least (2t+s+1). The maximum in the formula is a weighted independent set on a circular strip, not a rank. With no errors, two distinct input coordinates suffice precisely at cyclic distance 1 or 2. A fixed single XOR check never suffices for w>=3: the full mask and every mask missing one position occur. A linear character separating the full mask and all the single-deletion masks would have every coefficient zero, a contradiction. Two nearby direct bits are therefore also optimal among all fixed linear banks for error-free readout.

When (3\mid w), the optimum distance with M reads is exactly (\lfloor 2M/3\rfloor). The three residue classes modulo 3 are possible agreement sets, so one captures at least ceil(M/3) direct reads. Balance the reads across any three consecutive coordinates: any agreement set touches at most one of those coordinates. The same optimum holds even allowing arbitrary binary checks of the input: the three rotations of the repeated pattern 100 have the identical all-ones output. For those three preimages each read distinguishes at most two of the three pairs. This proves the same distance upper bound for any nonadaptive bank, even a bank selected as a function of the common output. Hence the exact minimum budget for t lies and s erasures is `ceil(3*(2*t+s+1)/2)` for these widths.

At all widths w>=3, rotation of a maximum independent set gives the upper bound `floor(M*(1-floor(w/3)/w))` on direct-read distance. Uniform multiplicities attain it whenever w divides M. Three consecutive positions establish the independent lower bound floor(2M/3).

## Parity can improve the rate off multiples of three

For w=4 the five possible collision masks are the four weight-three masks and the full mask. Four direct bits plus the parity of all four produce five tests each missing just one distinct mask. Balance M slots across these tests to get `floor(4M/5)`. No linear query separates all five (by the single-deletion argument), and totaling distances across five possible masks proves this finite optimum. This strictly improves on direct readout asymptotically, whose optimal distance rate is 3/4 on width 4.

If (3\nmid w), the backward three-state quotient in the linked starting proof shows that all fibers have at most two members. Unrestricted nonlinear checks therefore have a trivial distance-M construction: in each fiber label the lexicographically first preimage 0 and the second 1, and repeat this one function. It is the restriction to simple coordinate or parity queries that makes the sensor theorem meaningful. The fixed-wall strip likewise has a one-bit decoder (its last original input bit) by the backward scan in the starting proof.

## Replay

```js
for (let w=1;w<=16;w++) {
  const n=2**w, m=n-1, fibers=Array.from({length:n},()=>[]);
  for(let x=0;x<n;x++) {
    const left=((x<<1)&m)|(x>>(w-1)), right=(x>>1)|((x&1)<<(w-1));
    fibers[left^(x|right)].push(x);
  }
  const counts=new Uint32Array(n);
  for(const f of fibers) for(const x of f) for(const y of f) if(x!==y) counts[x^y]++;
  for(let d=1;d<n;d++) {
    const zeros=Array.from({length:w},(_,i)=>i).filter(i=>!(d>>i&1));
    let expected=2;
    if(zeros.length) expected=zeros.some((i,j)=>
      ((zeros[(j+1)%zeros.length]-i+w-1)%w)+1<3)?0:2**zeros.length;
    if(counts[d]!==expected) throw Error(JSON.stringify([w,d,counts[d],expected]));
  }
}
```

Next question: determine exact linear-parity readout rates at the remaining widths. The input to that optimization is now explicit: a binary query row must hit odd parity on the complements of all independent sets of the cycle square.
