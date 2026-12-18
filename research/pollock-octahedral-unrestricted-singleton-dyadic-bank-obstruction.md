# Unrestricted singleton lifts still miss on a dyadic and ternary center bank

The [earlier same-center dyadic obstruction](https://github.com/eliottcassidy2000/math/commit/51f17866828bf3637dd825968f4d2136401f78cb) fixes the canonical singleton representative. The later [2-adic isometry theorem](https://github.com/eliottcassidy2000/math/commit/ff4883fa8e5c6149b8ecec9e3ccf3d77837d4387) also excludes arbitrary singleton lifts on a different family for the purely dyadic bank. Here a new height family allows simultaneous exclusion of many additional axis multipliers. This is an obstruction to a seven-term template, not a counterexample to Pollock. [Brady's theorem](https://arxiv.org/abs/1509.04316) covers sufficiently large targets using genuinely different centers.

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

Choose K≡0 mod 6973568802=φ(3^21), add N≡178048 mod 3^20, and continue choosing the nearest N to the same real target. With these fixed congruences x−X₀=O(1/B), so the pure dyadic proof still applies for sufficiently large K.

For a=q·2^k with q=3^r, 1≤r≤20, put s=2^k. The same lock holds, since 6O(qs)≡2s mod4s for q odd. Again k≥K is impossible from the baseline; k=0 eventually fails since a=q is fixed while x stays away from integers by at least 1/4. For 1≤k<K set j=K−k and Z=X₀/s=(5/3)2^j. If Z²≥81q³, then x/s≥8q^(3/2) for sufficiently large K. The same binary clearance at j≥2 gives x−t≥2s/3. The upper bound for (x³−t³)/(s x²) is at most 24/64+o(1), a contradiction. Only finitely many j with 25·2^(2j)<729q³ remain.

Write t=u s−1 with u≡2 mod4. For each fixed j in that range the height fence, divided by s³, requires for all sufficiently large K
```
 27(u³+6q³) < 125·2^(3j) < 27(u³+24q³).
```
There are only finitely many candidate u, and equality at either endpoint is impossible modulo three. For these candidates, t≡u·2^(−j)−1 mod3^21. This determines O(t) modulo q because its index period is 3q. But N≡O(t) mod q: both the paired baseline 4a³+2a and the variable pair term are divisible by q. The exact replay verifies that the chosen residue 178048 mod3^20 avoids every candidate at each level. Thus the bank already fails simultaneously for q=1,3,9,…,3486784401.

One can add *any finite set* of odd multipliers each having a prime divisor ℓ>3. For each select such a divisor and impose a missed octahedral residue modulo ℓ, reusing one missed residue if a prime recurs. Such a residue exists by the [cubic collision calculation](https://github.com/eliottcassidy2000/math/commit/abfee9311c5d70820173ce2cc60876c849c85fd1). All chosen new conditions are compatible with the binary and ternary conditions by CRT. For each added center the paired terms are zero modulo its selected divisor, so whatever the singleton height, the target class cannot be attained. The constants in x−X₀=O(1/B) can depend on that finite bank. There is no claim for all powers of three simultaneously.

The degree-three square repair cannot rescue this one-address template: the failure occurs before testing a sum of three squares. This favors the [independent-axis chart](https://github.com/eliottcassidy2000/math/commit/4fadf5354ee5c9a50f276b0e6e80f3cd19dc3109), whose unrestricted positive-index coverage remains open.

The mixed-center escape already happens at the first pure-dyadic example, 808959: centers (1,32,64), offsets (0,6,40), and singleton 13 give indices (1,1,26,38,24,104,13). This concrete repair explains why the theorem excludes a decoding strategy but not that target itself.

## Replay

For each surviving target residue modulo 3^(r−1), retain the three singleton residues modulo 3^r. When raising the modulus, adding q=3^r to t changes O(t) by 3^(r−1) times a unit congruent to one mod three. Thus each root lifts uniquely after a target digit is chosen. Test each candidate port interval by CRT rather than listing its points: u≡(t+1)2^j mod3^(r+1) and u≡2 mod4. The interval endpoints come from exact integer cube roots.

```js
const mod=(a,m)=>(a%m+m)%m; 
function cb(a){let l=0n,u=1n;while(u**3n<=a)u*=2n;while(u-l>1n){const v=(u+l)/2n;if(v**3n<=a)l=v;else u=v;}return l;}
const O=t=>t*(2n*t*t+1n)/3n; let rows=[[0n,[0n,1n,2n]]],q=1n,counts=[];
for(let r=1;r<=20;r++){
 const old=q;q*=3n;const M=3n*q,Q=q**3n,I=[];
 for(let j=1;25n*(1n<<BigInt(2*j))<729n*Q;j++){
  const pow=1n<<BigInt(j),h=125n*pow**3n,b=h-648n*Q,c=h-162n*Q;
  if(c>0n){const l=b<0n?0n:cb(b/27n)+1n,u=cb((c-1n)/27n);if(l<=u)I.push([pow,l,u]);}
 }
 const hit=R=>R.some(t=>I.some(([pow,l,u])=>{const a=(t+1n)*pow%M,c=a+M*mod((2n-a)*M,4n);return l+mod(c-l,4n*M)<=u;}));
 const next=[];
 for(const [z,R] of rows)for(let j=0n;j<3n;j++){
  const w=z+j*old,T=R.map(t=>t+q*mod((w-O(t))/old,3n));
  if(!hit(T))next.push([w,T]);
 }
 rows=next;counts.push(rows.length);
}
if(counts.join()!=="2,5,6,9,20,30,66,106,141,260,373,881,1439,2367,4292,6114,14724,23520,49276,83948"||!rows.some(([z])=>z===178048n))throw Error("prefix scan");
if([1n,1n,26n,38n,24n,104n,13n].reduce((s,x)=>s+O(x),0n)!==808959n)throw Error("mixed repair");
```
