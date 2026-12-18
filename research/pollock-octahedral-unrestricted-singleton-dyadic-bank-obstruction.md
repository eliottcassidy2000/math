# Unrestricted singleton lifts still miss on a dyadic and ternary center bank

The [earlier same-center dyadic obstruction](https://github.com/eliottcassidy2000/math/commit/51f17866828bf3637dd825968f4d2136401f78cb) fixes the canonical singleton representative. We remove that restriction and exclude further axis multipliers. This is an obstruction to a seven-term template, not a counterexample to Pollock. [Brady's theorem](https://arxiv.org/abs/1509.04316) covers sufficiently large targets using genuinely different centers.

Let O(x)=(2x³+x)/3. A single center a with three paired branches and an unrestricted singleton uses
```
 N = 6O(a) + O(t) + 4a Σ b_i²,     t≥0, |b_i|≤a,
```
with integer indices. Zero summands are allowed. Put B=2^K, X₀=5B/3 and x=(3N/2)^(1/3). The exact height fence of this template is
```
 6a³ + t/2 + 3a ≤ x³−t³ ≤ 24a³ + t/2 + 3a.
```

## No pure dyadic center from K=6 on

Take N closest to 250B³/81 subject to N≡−1 mod 8B, so |x−X₀|<3/B. If a=s=2^k and k≥K, the baseline 6a³ already exceeds x³. For k≤K−1 the lock is t≡2s−1 mod 4s, not a preference for the canonical choice. Indeed 6O(s)≡2s, O permutes residues modulo 4s (its difference is an odd unit times the index difference), and O(2s−1)≡2s−1. Also t≤x.

At k=K−1, x/s lies between 3.3 and 3.4, so t=2s−1. The height fence then gives x³/s³≤32+4/s²<3.3³. For 1≤k≤K−2 the nominal X₀/s is 4/3 or 8/3 modulo four. The next eligible t lies above x: its nominal clearance is at least 2s/3−1≥1/3. The last eligible t lies at least 2s/3 below x, since the −1 shift compensates for the error 3/B. Thus (x³−t³)/(s x²)≥2/3. The upper fence gives instead at most 24/(6.6²)+1/(2sx)+3/x²<0.56. For s=1, x lies within 3/B of a nonintegral third; x−t>1/4 for every integer t≤x, so x³−t³>x²/4>24+x/2+3. The first four target examples are 808959, 6472703, 51781631 and 414253055.

## Simultaneous exclusion of a larger bank

Choose K≡0 mod 118098=φ(3^11), add N≡7 mod 3^10, and continue choosing the nearest N to the same real target. With these fixed congruences x−X₀=O(1/B), so the pure dyadic proof still applies for sufficiently large K.

For a=q·2^k with q=3^r, 1≤r≤10, put s=2^k. The same lock holds, since 6O(qs)≡2s mod4s for q odd. Again k≥K is impossible from the baseline; k=0 eventually fails since a=q is fixed while x stays away from integers by at least 1/4. For 1≤k<K set j=K−k and Z=X₀/s=(5/3)2^j. If Z²≥81q³, then x/s≥8q^(3/2) for sufficiently large K. The same binary clearance at j≥2 gives x−t≥2s/3. The upper bound for (x³−t³)/(s x²) is at most 24/64+o(1), a contradiction. Only finitely many j with 25·2^(2j)<729q³ remain.

Write t=u s−1 with u≡2 mod4. For each fixed j in that range the height fence, divided by s³, requires for all sufficiently large K
```
 27(u³+6q³) < 125·2^(3j) < 27(u³+24q³).
```
There are only finitely many candidate u, and equality at either endpoint is impossible modulo three. For these candidates, t≡u·2^(−j)−1 mod3^11. This determines O(t) modulo q because its index period is 3q. But N≡O(t) mod q: both the paired baseline 4a³+2a and the variable pair term are divisible by q. The exact replay verifies that the chosen residue 7 mod3^10 avoids every candidate at each level. Thus the bank already fails simultaneously for q=1,3,9,…,59049.

One can add *any finite set* of odd multipliers each having a prime divisor ℓ>3. For each select such a divisor and impose a missed octahedral residue modulo ℓ, reusing one missed residue if a prime recurs. Such a residue exists by the [cubic collision calculation](https://github.com/eliottcassidy2000/math/commit/abfee9311c5d70820173ce2cc60876c849c85fd1). All chosen new conditions are compatible with the binary and ternary conditions by CRT. For each added center the paired terms are zero modulo its selected divisor, so whatever the singleton height, the target class cannot be attained. The constants in x−X₀=O(1/B) can depend on that finite bank. There is no claim for all powers of three simultaneously.

The degree-three square repair cannot rescue this one-address template: the failure occurs before testing a sum of three squares. This favors the [independent-axis chart](https://github.com/eliottcassidy2000/math/commit/4fadf5354ee5c9a50f276b0e6e80f3cd19dc3109), whose unrestricted positive-index coverage remains open.

## Replay

```js
const D=3n**11n,I=(D+1n)/2n, mod=(a,m)=>(a%m+m)%m;
function cb(a){let l=0n,u=1n;while(u**3n<=a)u*=2n;while(u-l>1n){const v=(u+l)/2n;if(v**3n<=a)l=v;else u=v;}return l;}
let L=[0], counts=[],left=[];
for(let r=1;r<=10;r++){
 const p=3n**BigInt(r),Q=p**3n,S=new Set;let inv=1n,n=0;
 for(let j=1;25n*(1n<<BigInt(2*j))<729n*Q;j++){
  inv=inv*I%D;const h=125n*(1n<<BigInt(3*j)),lo=h-648n*Q,hi=h-162n*Q;if(hi<=0n)continue;
  const l=lo<0n?0n:cb(lo/27n)+1n,u=cb((hi-1n)/27n);
  for(let c=l+mod(2n-l,4n);c<=u;c+=4n){n++;const t=mod(c*inv-1n,D);S.add(Number(t*(2n*t*t+1n)/3n%p));}
 }
 L=L.flatMap(x=>[x,x+Number(p)/3,x+2*Number(p)/3]).filter(x=>!S.has(x));counts.push(n);left.push(L.length);
}
if(counts.join()!=="1,3,13,54,50,416,687,3229,13573,20674"||left.join()!=="2,5,6,9,20,30,66,106,141,260"||Math.min(...L)!==7)throw Error("CRT replay");
```
