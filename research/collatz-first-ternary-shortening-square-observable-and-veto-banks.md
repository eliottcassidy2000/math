# The first shortening prime is visible in the square tests

Apply the [first ternary shortening prime p₀=19,131,877](https://github.com/eliottcassidy2000/math/blob/92c37a3c85dfa0809c9ccb5322ee1dcc8ddc8b42/research/collatz-pell-first-ternary-period-shortening-at-square-plus-one-prime.md) to the [3,406 marked prefix-repair rows through length 83](https://github.com/eliottcassidy2000/math/blob/f2242d1ed7e2d37ada15557bf317cf8150c66a6c/research/collatz-pell-shared-phase-three-prime-cores-and-56-state-join.md). For each repair retain the **same integral marked origin**, first move by the unshortened stride, and then constrain the exponent by that row's original ternary mark. All rows have at least two ternary digits of marking, so in unshortened stride units the marked orbit is exactly the indices divisible by 9. This changes the square-by-square verdict, not just the raw orbit period.

| Chart | Rows | Pass both squares somewhere on the unshortened orbit | Pass both on the marked orbit | New vetoes caused by the mark |
|---|---:|---:|---:|---:|
| 5/13 | 2822 | 2666 | 504 | 2162 |
| 12/13 | 584 | 578 | 239 | 339 |

For an early 5/13 example on original cylinder 7208444259323 at repair cap 73, repaired address 52962029169245 mod 68630377364883 and offset mark 0, the unshortened joint square phases are {2,3,6,7,8} modulo 9. Phase zero is forbidden. This is a genuine mark-induced veto on the same seed ray, not separate choices of seed.

The raw state clock of 12/13 has period 36 but its squared seed read has period dividing 18. Indeed the half-turn of the split norm-one clock is −1, so the coefficient being squared changes sign. After the ternary marking this implies observable period at most two even though the raw marked state still has period four. The joint square mask has the full observable unshortened period on 2658 of the 5/13 rows (period 9) and on 569 of the 12/13 rows (period 18). These are statements about these marks and prime, not unrestricted Pell trajectories.

## Banks after adding the large prime

Across the fixed 3,406 rows, permit the odd primes from 7 through 97 and p₀. The minimum bank size is **four**, allowing exact same-exponent gluing. The four banks at this size are
     
    {11,29,31,89},  {11,31,37,89},
    {11,31,89,p₀},  {11,37,71,p₀}.
     
The first three already kill every row by a single prime's empty square-by-square mask. The last needs cross-prime gluing. In particular the cap-31 five-prime theorem is not contradicted: the first smaller-size bank needs cap **89** among these primes. The large prime offers another way to pay for four tests, not a route below four in this menu.

## Reproduction

Use the [same marked replay](https://github.com/eliottcassidy2000/math/blob/992ec2e253f7ff877ba835202d82d38b9de12957/research/collatz-shared-prefix-82-cross-prime-phase-gluing-13-29.md), setting its visit cap to 83. In the loop in `merge`, first take `pr=[19131877n]`. Set g to the unit raised to `r.Odd*step` instead of h; keep z and c unchanged. Do not allocate p₀ square residues: for an endpoint a use (a=0) or Euler's test (a^{(p₀-1)/2}=1) modulo p₀. Then the mark allows exactly indices 0 modulo 9 in each B mask. To recover mask periods, take the smallest divisor d of n with B+d=B mod n; do the same for L and R if needed. The same run with g restored gives the marked reports used for the bank calculation.

Append the following to the two runs after saving their marked RAW rows as `R` (all tested primes 7–97, excluding 2,3,5) and `S` (p₀ only). Multiple marked rows sharing a cylinder remain distinct.

```js
const V=R.map((r,i)=>{
 const s=S[i];if(r.Q!==s.Q||r.v!==s.v||r.M!==s.M||r.cap!==s.cap||r.offset!==s.offset)throw Error("mark");
 return r.phases.concat(s.phases);
});
const P=V[0].map(z=>z.p),all=(1n<<BigInt(V.length))-1n;
const veto=P.map((p,j)=>V.reduce((m,r,i)=>r[j].B.length?m:m|1n<<BigInt(i),0n));
const gcd=(a,b)=>b?gcd(b,a%b):a;
function possible(Q){
 const T=Q.map((r,i)=>{
  let n=1;for(let j=0;j<Q.length;j++)if(j!==i){let d=gcd(r.n,Q[j].n);n=n*d/gcd(n,d);}
  return {n,B:[...new Set(r.B.map(x=>x%n))]};
 });
 const N=T.reduce((a,r)=>a*r.n/gcd(a,r.n),1);
 for(let h=0;h<N;h++)if(T.every(r=>r.B.includes(h%r.n)))return true;
 return false;
}
const good=[],local=[];
function scan(a,s,k,mask){
 if(a.length===k){
  if(mask===all){local.push(a.map(i=>P[i]));good.push(a.map(i=>P[i]));return;}
  for(let j=0;j<V.length;j++)if(!(mask>>BigInt(j)&1n)&&possible(a.map(i=>V[j][i])))return;
  good.push(a.map(i=>P[i]));return;
 }
 for(let i=s;i<P.length;i++)scan([...a,i],i+1,k,mask|veto[i]);
}
for(let k=1;k<=3;k++){scan([],0,k,0n);if(good.length)throw Error("smaller bank");}
scan([],0,4,0n);
if(String(good)!==String([[11,29,31,89],[11,31,37,89],[11,31,89,19131877],[11,37,71,19131877]])||
 String(local)!==String(good.slice(0,3)))throw Error("four-prime census");
```

This is a finite local exclusion of the named square-repair rows. It does not rule out other inverse words or prove positive Collatz descent.
