# Digit cubing across all bases: the exact conserved marks and the topology of basins

This continues the [decimal cycle/decomposition note](decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md), [digit moments and signed 13/26](parity_dual_cube_digits_singer_13_26_20261204/README.md), [fourth-power address filters](micro_macro_descent_atlas_20261205/FOURTH-POWER-ADDRESSES-CUBIC-DIGITS-AND-PRIME-PACKETS.md), [Collatz report-and-run](collatz_report_run_six_branch_fan_20261204/README.md), and [1105/3315](1105_3315_moore_carmichael_gaussian_frobenius_20261208.md).

## 1. The universal one-step theorem

Let b≥2, e≥2, and C_(b,e)(n)=sum of e-th powers of its base-b digits. Define
  G(b,e)=product of p over p|b−1 with p−1|e−1.
For every fixed m, as n is sampled uniformly from [0,X), the pair
  (n mod m, C_(b,e)(n) mod m)
tends to the **uniform** law on all (r,s) with r≡s mod gcd(m,G(b,e)). The convergence is exponentially fast in the digit length for complete digit boxes; for general X there is a power-saving error in the probability for each pair with b,e,m fixed.

Proof. For a full digit box b^L write the pair as the sum of independent digit contributions (b^j d,d^e) over Z/m. Split m=m_good m_bad, where m_bad consists of all prime powers supported on b. Choose J so that b^j≡0 mod m_bad when j≥J. After conditioning on the first J digits, the tail has only the input at m_good and the output at m_good and m_bad to mix; on the good part its contribution changes periodically in j. On the two good coordinates one full period generates the subgroup spanned by:
  (1,1), (b−1,0), and (0,d^e−d) for 0≤d<b.
Indeed use digit 1 at each position, subtract consecutive position contributions, and subtract d copies of the digit-1 contribution from digit d. Conversely each contribution is a combination of these. If the good modulus is 1 this statement is vacuous. In the bad output component a suitable multiple m_good of any digit-1 generator is a vertical unit, so it mixes independently. The good subgroup is exactly r=s mod g, g=gcd(m_good,b−1,gcd_d(d^e−d)). For p|b−1, the digit alphabet contains all residues mod p and also p itself. The first fact says p divides this gcd exactly when p−1|e−1; the second rules out p² because p^e−p has valuation 1. Thus g=gcd(m,G). Since zero digit is present, the period convolution has a nontrivial Fourier multiplier of magnitude strictly below one on every character nontrivial on the generated subgroup: otherwise all digit phases on every position would agree with the phase of digit 0. Repeated periods give exponential convergence. The first J digits give a genuinely uniform bad input because b^J is divisible by m_bad; their shifts never change the good equality mod g. For non-box cutoffs, partition [0,X) into digit boxes with fixed high prefixes; those fixed contributions preserve the same subgroup relation. The total size of boxes shorter than half the leading digit length is O_b(√X) and the other boxes use the same exponential estimate.

This establishes **every** universal one-step modular invariant of the form n=C(n) (mod m), and all feasible pairs of residues, not merely an upper bound. For e=3, G=gcd(b−1,6); for e=2 or 4 only parity can survive, and for e=5 the eligible primes are 2,3,5. For e=7 they are 2,3,7. Conditions with a given prime still require p|b−1. The transition carries no universal extra modulus under repeated observations of one step; it does not assert independence of iterated steps.

## 2. A stronger Vitali-style result: exact arithmetic-progression accessibility

For a given positive cycle let c be its common residue mod G. Its basin meets **every** arithmetic progression n≡r mod m with r≡c mod gcd(m,G), and it meets that progression infinitely often. No other progression is possible.

Proof. Choose a periodic point a in the cycle and targets q=a b^k. Since C(q)=C(a), every q is in the desired basin, and some unbounded subsequence has constant residue s mod m. Necessarily s=c modulo gcd(m,G). The one-step theorem finds a finite n_0 with n_0≡r and C(n_0)≡s mod m. Choose q≥C(n_0) in the subsequence, and at high positions that are all in one eventual period class of b^j mod m, insert exactly q−C(n_0) digits equal to 1. These positions have equal weight mod m, and their number is a multiple of m, so the input residue is unchanged. All positions are above the digits of n_0, no carry occurs, and the exact output is q. Unbounded q give distinct starts. This is a constructive proof of accessibility; the support theorem used to find n_0 can be made finite by a subgroup enumeration.

Consequences: the profinite closure of a single basin is exactly its fiber mod G. In the topology of base-b suffixes, every basin is dense, because gcd(b,G)=1. There is no fixed suffix test, and no finite congruence test can tell two basins with the same mod-G color apart. A simpler suffix-only proof is to append as many high 1s as needed to hit a large q while keeping the prescribed suffix. This is not a claim about natural densities or relative frequencies of basins.

Moreover C itself is nowhere continuous as a function on ordinary integers endowed with the base-b-adic topology, even with output only read mod m>1: replace n by n+b^J for arbitrarily large J above its last digit, adding exactly 1 to the digital sum while the input converges to n. Compare the Collatz shortcut, whose first k parity decisions are decided mod 2^k. The distinction is position information versus additive global content, not just two recurrence formulas with three in them. The old exact mergers at 125 and 44 for the six starts (55,250,133,160,217,352) remain mergers in the Collatz system, rather than the digit-cubing cycles.

## 3. Reading the residue leaks, not just conservation

Since d³−d=d(d−1)(d+1), C_b(n) agrees mod3 with the sum of all digits. If b≡1 mod3 this is n; if b≡−1 the input is the difference between the sums E,O at even and odd positions while the output is E+O; if 3|b the input is the last digit but the output still needs the entire word. Squaring the radix when b≡−1 mod3 changes the reading exactly: the grouped-digit cube sum C_(b²)(n)≡E−O≡n mod3, while the ungrouped sum is E+O. Carrying which slot a digit came from restores the correspondence. Mod8 even digit cubes are zero and odd digit cubes equal the original digits, so output mod24 is recovered from total digit sum mod3 and the sum of odd digit values mod8. When b is coprime to 24, the input weights b^j mod24 have period at most two, independently of those cubing colors.

In base ten mod9, the colors {0,3,6,9}, {1,4,7}, {2,5,8} contribute 0,+1,−1, respectively. The old p²qr alphabet gives a concrete three-cycle on each of the last two colors and (3,6,9), with 0 fixed, preserving the report but not the integer. The one-step theorem says joint (n,C(n)) mod9 is uniform on exactly 27 pairs, three options of output for each input: mod3 survives, mod9 does not. The old third-moment example (2,2,5) vs (4,1,4) has the same sum and squared norm, but its cubes differ by 12; their mod3 equality survives while their third moments and cube outputs differ.

## 4. Exhausted finite cores and genuinely different roles of 9, 15, 33

For exponent 3, every b≥2 orbit enters [0,4(b−1)^3]. For k≥5 digits, k(b−1)^3<b^(k−1): at k=5 the maximum over real b≥2 of 5(b−1)^3/b^4 is 135/256 (at b=4); increasing k preserves the inequality. The interval lies below b^4 and is forward invariant. This allows exact census with the recurrence F[n]=F[floor(n/b)]+(n mod b)^3.

For decimal, positive cycles by mod3:
  0: 153 (one attracting cycle, one periodic integer).
  1: 1, 370, (136,244), (919,1459), (55,250,133), (160,217,352) (six, twelve).
  2: 371, 407 (two, two).
In particular every positive decimal multiple of 3 goes to 153, which is a finite-basin uniqueness fact on top of conservation. Same number of attracting cycles can hide entirely different arrangements:
  base 4: 9 attractors, 9 periodic integers, all fixed; mod3 cycle counts 1,4,4.
  base 10: 9, 15, longest 3; mod3 cycle counts 1,6,2.
  base 21: 9, 58, longest 20; parity, not mod3, is the conserved register.
  base 33: 11, 94, longest 33; starts 5,11,15 all meet the **same** 33-cycle, with least state 1035; start 33 goes straight to 1 as in any base equal to the start.
Across bases 2 through 64 the longest positive cycle found is 309 (base 48, minimum state 343); base 63 has a 301-cycle. These are exhausted finite ranges, not record claims beyond 64.

The two numbers in the preceding thread exchange roles under radix:
  n=3315 in base 1105 reads 30 -> 27, has 431 transient steps and then a 15873-cycle (minimum 43497, all 0 mod3).
  n=1105 in base 3315 is one digit, then 1105^3, has 46066 transient steps and then a 18691-cycle (minimum 1432947, with 6271,6134,6286 points in residues 0,1,2).
  n=b always goes to 1 immediately.
The cycles here were independently checked with BigInt; the huge bases were not censused. The first period factors as 3·11·13·37, and the second is prime. 18691 does occur as the lower endpoint of the old Chan–Pak +2 rail 18691→18693, but that endpoint and the period count have no established mechanism in common. The structural link between the large-base examples is instead that 1105 preserves mod3 in its digit-cube map and 3315 discards that invariant. Both preserve parity.

## Replay
```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function C(n,b){let s=0;for(;n;n=Math.floor(n/b))s+=(n%b)**3;return s;}
function census(b){
 const M=4*(b-1)**3, f=new Uint32Array(M+1),state=new Int32Array(M+1),cy=[];
 for(let i=1;i<=M;i++){f[i]=f[Math.floor(i/b)]+(i%b)**3;if(f[i]>M)throw Error('invariance');}
 for(let i=1;i<=M;i++){let j=i;if(state[j])continue;while(!state[j]){state[j]=i;j=f[j];}if(state[j]===i){let u=[j],k=f[j];while(k!==j){u.push(k);k=f[k];}let z=u.indexOf(Math.min(...u));cy.push(u.slice(z).concat(u.slice(0,z)));}}
 cy.sort((x,y)=>x[0]-y[0]);const g=gcd(b-1,6), classes=Array(g).fill(0).map(()=>[0,0]);
 for(const cy0 of cy){let r=cy0[0]%g;classes[r][0]++;classes[r][1]+=cy0.length;if(cy0.some(x=>x%g!==r))throw Error('class');} 
 return {b,g,n:cy.length,per:cy.reduce((m,x)=>m+x.length,0),L:Math.max(...cy.map(x=>x.length)),classes,cy};
}
function orbit(b,n){let a=[], seen=new Map();while(!seen.has(n)){seen.set(n,a.length);a.push(n);n=C(n,b);}return [a.slice(0,seen.get(n)),a.slice(seen.get(n))];}
function twoFix(b){let M=new Map();for(let y=0;y<b;y++){let k=y*y*y-y;if(!M.has(k))M.set(k,[]);M.get(k).push(y);}let out=[];for(let x=1;x*x<=b;x++)for(let y of M.get(x*(b-x*x))??[])out.push([x,y,x*b+y]);return out;}
const results=Array.from({length:63},(_,i)=>census(i+2));
console.log(results.filter(x=>[2,3,4,5,6,7,8,9,10,11,15,16,17,21,23,24,27,33,36,48,55,57,63,64].includes(x.b)).map(({cy,...x})=>x));
console.log(results.find(x=>x.b===10).cy);
console.log(results.filter(x=>x.L===Math.max(...results.map(y=>y.L))).map(x=>[x.b,x.cy.filter(y=>y.length===x.L).map(z=>[z[0],z.length])]));
console.log([1105,3315].map(b=>[b,twoFix(b),orbit(b,1105).map(x=>[x.length,x.slice(0,3),x.slice(-3)]),orbit(b,3315).map(x=>[x.length,x.slice(0,3),x.slice(-3)])]));
function go(B,N){let b=BigInt(B),n=BigInt(N),seen=new Map(),a=[];function C(n){let s=0n;for(;n;n/=b)s+=(n%b)**3n;return s;}while(!seen.has(n)){seen.set(n,a.length);a.push(n);n=C(n);}let i=seen.get(n),cy=a.slice(i),t=cy.reduce((p,x)=>x<p?x:p),cnt=[0,0,0];for(let x of cy)cnt[Number(x%3n)]++;return [B,N,i,cy.length,String(n),String(t),cnt];}
function fac(n){let a=[];for(let p=2;p*p<=n;p++)while(n%p===0){n/=p;a.push(p);}if(n>1)a.push(n);return a;}
console.log([go(1105,3315),go(3315,1105)]);
console.log([15873,18691,46066].map(x=>[x,fac(x)]));
console.log([5,10,11,15,33].map(b=>[b,[5,11,15,33].map(n=>go(b,n).slice(2))]));
```

References for prior digit-cycle classification: [Grundman–Teeple, Generalized Happy Numbers](https://www.fq.math.ca/Scanned/39-5/grundman.pdf); [their work on sequences in small bases](https://cs.uwaterloo.ca/journals/JIS/VOL10/Grundman/grundman5.pdf). No historical novelty claim for the classical decimal attractors.


## 5. Gaussian fixed points, and an exact inverse at every sufficiently large output

For square-digit sums a nontrivial fixed point has exactly two digits u,v. Thus ub+v=u²+v² and
  (2u−b)²+(2v−1)²=b²+1.
Equivalently, a given 2-digit fixed integer n must be a sum of two squares; test each ordered representation n=u²+v² by b=(n−v)/u and 0≤v<b, 0<u<b. Indeed once there are three or more digits, the excess of place value over the square on the leading digit alone exceeds the largest possible negative contribution from squaring the units, and all other non-unit positions contribute nonnegatively. The only single-digit fixed positive integer is 1.

1105 is fixed in **exactly** two square-digit bases: 47 with digits (23,24), and 268 with digits (4,33). The first is the general family b=2u+1, n=(b²+1)/2 with digits (u,u+1); it is the unit-gap Pythagorean hypotenuse attached to odd leg b. In base 47 the entire square-digit fixed-point chart is a parity slice of the Gaussian shell of norm 2210=2·1105. It has 15 fixed points, sharing just 1,153,250 with the 15 periodic points of decimal cubing. In particular 250 is fixed in that square chart but not in the cube chart. Base 268 has 17 fixed points and shares only 1 and 1105 with the base-47 chart. By contrast 3315 is **not** a square-digit fixed point in any base, because 3 is inert in the Gaussian integers and occurs to odd exponent. This is a direct transfer of the Gaussian obstruction, not an inference from the crossed cube periods. Also 35 cannot be fixed by digit squaring in any base (inert 7), but is fixed by digit cubing in base 11: digits (3,2) give 27+8=35.

The progression argument in §2 gives more than basin access. For fixed b,e,m and an input class r, **every sufficiently large output Y** satisfying Y≡r mod gcd(m,G) has an exact predecessor in that class. Choose a finite witness n_0 for each allowed output residue s mod m by §1; after that, pad with Y−C(n_0) high 1s in one eventual weight phase. A direct bounded alternative for cubes is to choose the low suffix that fixes the part of the input supported on primes dividing b, start with the required number of high 1s, replace eight 1s by one 2 at the same phase (shift −6), and independently move one 1 forward a phase (shift b−1). Both moves preserve the exact output. For general e replace d^e units by one d to shift d−d^e. This explains why a nonzero local modular invariant is the only obstruction to sufficiently large outputs in any one input class.

No finite census can cap cycle lengths across all bases. The [Hargreaves–Siksek construction](https://samirsiksek.github.io/siksek.github.io/papers/harsik.pdf), §5, gives arbitrary period r≥2 for cubes with b=2^(3^(r−1))−1. Start at 2: until the last transition each input is a single digit and cubes; 2^(3^(r−1))=b+1 is then written 11 and returns to 2. In fact this family keeps b≡1 mod3 and is odd, so even fixing the strongest cube conservation register G=6 does not bound the cycle lengths.

### Extra replay
```js
function pairs(n){let a=[];for(let u=1;u*u<n;u++){let v=Math.sqrt(n-u*u);if(Number.isInteger(v)&&(n-v)%u===0){let b=(n-v)/u;if(b>Math.max(u,v))a.push([b,u,v]);}}return a;}
function fixed(b){let a=[1];for(let u=1;u<b;u++)for(let v=0;v<b;v++)if(u*b+v===u*u+v*v)a.push(u*b+v);return a;}
console.log([pairs(1105),pairs(3315),fixed(47),fixed(268)]);
```
