# The two length-83 Collatz vetoes need only four and eight ternary digits

[Heraclitus's landing-4 certificate](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md) eliminates two last inverse tapes using a common Pell exponent. The decisive ternary marks can be moved before the expensive full phase lift: **modulo 81 and 6561, respectively**. These precisions are minimal for these two individual prime vetoes given the original integrality and dyadic exponent registers. The surviving (32,32) pair and the inverse-length frontier are unchanged.

Write `b_e` for the second coordinate of `(1+√6)(5+2√6)^e`. For a tape with ternary target `x` and square expression `F(A b_e²+B)`, precompute:
1. the full state period `d_p` at each late prime and the table `e mod d_p → b_e² mod p`;
2. the full state period `d_k` at `3^k` and the inverse table `x mod 3^k → {s mod d_k : b_s²=x mod 3^k}`;
3. which pairs of the original integrality and dyadic exponent residues, `z mod 14755320498` and `f mod 131072`, agree by gcd with each other and with a tabulated exponent.

Keep an exponent at the late prime only when some `s,z,f` are jointly compatible with it. All six pairwise gcd conditions are necessary and sufficient for a common integer exponent by generalized CRT. If none of the remaining square expressions are squares (zero included), reject. This is an exact rejection using only coarse ternary data, not a claim that pass implies a genuine square source. The [old shared 56-state bank](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) retains selected exponent marks; the [shared-digit/cycle method](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md) explains why independent witnesses cannot replace the common exponent.

| Prime | Actual state period | Last insufficient mark: compatible phases / square phases | First sufficient mark: compatible phases / square phases |
|---:|---:|---|---|
| 82241 | 82242 | mod 27, x=22: 12 / 2 | mod 81, x=22: 4 / 0 |
| 139969 | 34992 | mod 2187, x=1120: 6 / 3 | mod 6561, x=3307: 2 / 0 |

The second prime's period is one quarter of the nominal norm-group bound. Its original two phase addresses reduce to 11749 and 31432 in the actual period and give the same nonsquares 118187 and 76408. The first gives 45067 and 75136, each twice. Monotonicity under refining the ternary mark gives minimality from the immediately preceding precision. The first sufficient marks leave exactly the same actual-period phases as the full census, but this equality is specific to these two tapes.

To use the test before full lifting, in `v_classes` of the linked code take `Q=3^k` directly (only when the tape provides at least that precision). The exact division by `3^(g+20)` stays; the linear inverse of `ca/3^g` can be cached by length and odd count. The rest is a coefficient residue and a precomputed phase-mask test. This moves the two vetoes ahead of the full phase lift and late-prime scans, **not** ahead of word generation as stated. A genuine prefix pruner would have to prove that every reachable suffix coefficient class fails; the two word-specific vetoes do not imply that.

## Standalone Node replay

```js
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
const same=(a,m,b,n)=>(a-b)%gcd(m,n)===0;
const E=[4920977179,13043710528,5666050279,12298637428],
      S=[23573,64920,89109,130456],N=14755320498,M=131072;
function orbit(p){
 let t=[],a=1,b=1;
 do {t.push(b*b%p);[a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}while(a!==1||b!==1);
 return t;
}
const F=13728288102598653089084762463260389296n,
      A=51079184371333440088275164418915489432n;
for(const [p,k,x,B,d,expected] of [
 [82241,4,170884336048798n,-166768661208745275374069499403009994472n,82242,[[12,2],[4,0]]],
 [139969,8,182546676450940n,-5340846191722606774019764652577861528n,34992,[[6,3],[2,0]]]
]){
 for(let t=2;t*t<=p;t++)assert(p%t);
 const mod=z=>Number((z%BigInt(p)+BigInt(p))%BigInt(p));
 const a=mod(F*A),b=mod(F*B),t=orbit(p);
 assert.equal(t.length,d);
 const sq=new Set(Array.from({length:p},(_,j)=>j*j%p));
 for(let i=k-1;i<=k;i++){
  const q=3**i,v=Number(x%BigInt(q)),g=orbit(q);
  const phases=g.flatMap((u,j)=>u===v?[j]:[]),rows=[];
  for(let e=0;e<d;e++)if(E.some(z=>same(e,d,z,N)&&
    S.some(f=>same(e,d,f,M)&&same(z,N,f,M)&&phases.some(s=>
      same(s,g.length,e,d)&&same(s,g.length,z,N)&&same(s,g.length,f,M)))))
   rows.push([e,(a*t[e]+b)%p]);
  assert.deepEqual([rows.length,rows.filter(([e,u])=>sq.has(u)).length],expected[i-k+1]);
  console.log(p,q,v,rows);
 }
}
```
