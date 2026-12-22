# A full disjoint-shell binary quotient sieve for every fixed power

22 December 2026. Exact necessary local test, strengthening the first unequal digit root density of 2727f452ad856562604c67b6bae9fbbe2d38455a and the reverse carry search.

Suppose n^k A=B for positive decimal 0/1 integers, remove trailing decade factors and normalize A and B to end in 1. Put m=n^k, r=v_10(m-1) finite, and D=(m-1)/10^r. Define the finite residue bank

    T_r = { s a^(-1) mod 10^r :
       a = 1+sum_(i=1)^(r-1) a_i 10^i, a_i in {0,1};
       s = epsilon + sum_(i=1)^(r-1) s_i 10^i,
       epsilon in {-1,1}, s_i in {-1,0,1} }.

**Exact shell test.** For fixed r, a pair of binary units A,B solving mA=B modulo 10^(2r), with first different digit at r, exists iff D mod 10^r lies in T_r.

Proof: the first r binary digits of A and B agree, because m=1 mod10^r. Their difference divided by 10^r at the next r positions is precisely a signed-digit word s, with units ±1. Multiplying mA=B and reducing after division gives D a=s mod10^r. Conversely choose the shared r low bits to be a and choose the independent upper r bits of A and B with each prescribed signed difference s_i: +1 means 0->1, -1 means 1->0, 0 permits equality. Then mA=B mod10^(2r). The two disjoint blocks are why the complete r-tap test is exact; it does not assume an infinite packet exists.

All |T_r| can be computed by pair-quotient enumeration; a trivial bound is |T_r| <= 2*6^(r-1).

## Exact varying-root shell densities for any k

Let a=v_2(k), b=v_5(k), g=gcd(k,4), J=2^(a+1) for even k and 1 for odd k. Put H=max(a+2,b+1) when k is even, H=b+1 when odd. For r>=H, every D in T_r has precisely J*g*5^b kth roots of 1+10^r D modulo 10^(2r). Below H none do. Indeed the 2-adic factor of the target has v2(target-1)=r and the 5-adic factor has v5(target-1)=r. The cyclic unit groups on the 5-side and sign-times-cyclic units on the 2-side give the same membership criteria and kernel size as the first-tap argument, now at modulus 10^(2r). For r=1, allowed only for odd k prime to5, the power map modulo100 is an automorphism, consistent with the formula.

The exact natural density of integer roots passing this full disjoint-shell sieve is therefore

    J*g*5^b sum_(r>=H) |T_r|/100^r.

For the natural density, the shells are disjoint, and the omitted r>=R lie in the roots of n^k=1 mod10^R, a bounded number of residue classes for fixed k as R increases. Thus the series computes the density, not just a heuristic expectation. It is an upper bound on actual finite-packet survivors.

The coarser count from first taps alone weights each shell by 2*10^(-r-1); the new relative upper factor at level r is (6/10)^(r-1). This is a uniform exponential extra saving in the shell depth, and for k=2^a the savings increase with a. The full ratio bank is still much cheaper than exploring all future carries.

## Square values and exact certificate

Exact counts r=1..8 are 2,8,34,164,818,4302,23258,129458. For squares, H=3 and J*g*5^b=8. The partial density through r=8 is exactly 0.0002858107802064; the remaining tail is <= (16/6)*(0.06)^9/(1-0.06) < 0.00000000002859. Thus the sieve density is between 0.0002858107802064 and 0.000285810808796. Compared to the older first-tap 2/1125, this is a factor >6.22; compared to the old +/-1 mod50 screen (density .04), it is almost 140-fold. It does not assert any of those residues give actual square quotients.

If a 6/7 tape has long runs of six, then baseline n^k=1 mod3 is another independent factor: density gcd(k,2)/3. If it has long seven runs, baseline n^k=1 mod9 gives density gcd(k,6)/9, independent of the base-ten shells.

```js
function eg(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}return x}
let expected=[2,8,34,164,818,4302,23258,129458];
for(let r=1;r<=8;r++){
  let m=10n**BigInt(r),a=[1n],s=[1n,-1n];
  for(let j=1;j<r;j++){
    let t=10n**BigInt(j);
    a=a.concat(a.map(v=>v+t));
    s=s.concat(s.map(v=>v+t),s.map(v=>v-t));
  }
  let R=new Set();
  for(let x of a){
    let iv=(eg(x,m)+m)%m;
    for(let y of s)R.add(((y*iv)%m+m)%m);
  }
  if(R.size!==expected[r-1])throw Error("quotient count");
}
```

## Archive structural routes

* [May simplex-cuboid doubling](https://github.com/eliottcassidy2000/math/commit/4e696c02fc2433095ae27afd9e245d004376d7f5): the two halves around the diagonal are disjoint independent choices. This is exactly why the 2r-digit test can assign low words and high difference words separately.
* [June Schur arity and sum-free grading dichotomy](https://github.com/eliottcassidy2000/math/commit/7772e673453688066d38f677918eb20bd98ab403): a binary pair produces a three-choice signed difference; retain that ternary fiber instead of a binary projection.
* [June ramification/Pisano shell tower](https://github.com/eliottcassidy2000/math/commit/949daeda27524f68be071284efae429b3fb0035b): valuation depth determines which local clock is active. Here the first mismatch selects a disjoint shell, and the count on that shell is a signed quotient rather than a scalar valuation.

No unrestricted square quotient proof or pi-specific digit theorem is claimed.