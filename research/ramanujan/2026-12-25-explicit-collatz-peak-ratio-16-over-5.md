# Explicit all-minimum exclusion: shortcut Collatz cycles must have peak/minimum >16/5

This upgrades the [asymptotic peak entropy](https://github.com/eliottcassidy2000/math/commit/22814821d046a4e365ed1fc5ddaf765c1170d28a) to a concrete uniform relative exclusion. **Every nontrivial positive shortcut Collatz cycle has P/x>16/5=3.2**, using the published computational verification up to 2^71 and a short exact continued-fraction bridge. It does not assume any unpublished bound or recent unverified preprint. This is not an exclusion of all cycles.

Primary inputs:
* D. Barina, [Improved verification limit for the convergence of the Collatz conjecture](https://link.springer.com/article/10.1007/s11227-025-07337-0), 2025, gives x≥2^71 for any nontrivial cycle.
* Simons–de Weger, [Theoretical and computational bounds for m-cycles](https://math.deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf), Lemma 12, specializes the published Rhin lower bound to positive cycles: for a odd steps and k total shortcut steps, Λ=k ln2−a ln3>exp(−13.3(0.46057+ln a))>2^(-9)a^(-13.3). The product formula gives 0<Λ≤a/(3x).

## Explicit word bound per minimum bin

Suppose P≤(16/5)x. Let e=floor(log₂ x)≥71. There are no cyclic substrings 111 or 00 (three odds increase by at least 27/8>16/5; two evens would exit below x). Thus the cycle parses into C=10 and E=110, with each entrance in [x,8x/5]. Let J=ceil(10(e+4)/27), L=ln(3/2), α=ln(9/8), W=ln(8/5), Δ=W−L=ln(16/15). A J-block word has length dJ+O(1), with exact d=ln3/L>2.7; the lower error in the physical length is at most (W+5J/(9x))/L<2. Thus the word has ≥e+2 bits. Its entrance is unique modulo 2^(e+2) within [x,8x/5]. Distinct entrances in the primitive cycle supply distinct cyclic words, even when a word wraps around the period.

In the nominal rotation with step α/L on the unit circle, possible lift values are uniquely zero outside the arc [0,Δ/L] and its backward error guard of size 5J/(9xL). Everywhere at most two lifts are possible. For e≥71 the enlarged arc has total length <0.16 (e.g. Δ/L<0.1599 and the error <0.0001). Partition the initial phase at each of the three pullback endpoints per time j=0,...,J; including singleton endpoints, ≤8(J+1) cells. Within each cell the ambiguous visit set and wrap counts are fixed; every lift sequence determines the C/E word.

The following three rational approximations to α/L suffice:
```
 p/q      absolute error bound    max visits per q-block
 9/31          1/6000                     6
 52/179        1/70000                   30
 113/389       1/3500000                 63
```
Each follows by rational log enclosures below. In any q consecutive rotation sites, positions are at distance <q*error from a translated exact q-grid, so the number in the arc is at most floor(q(0.16+2q*error))+1, giving the table even for a truncated block. Define
```
A(e)=min(6 ceil((J+1)/31),30 ceil((J+1)/179),63 ceil((J+1)/389)).
U(e)=24(J+1) 2^A(e).
```
At most 8(J+1)2^A(e) cyclic macro words are possible, and each macro has ≤3 shortcut steps; hence a≤k≤U(e).

## All sufficiently large bins without a computation

Use only q=389. Since J≤10(e+4)/27+1, A(e)≤0.06e+64, and for e≥10000, 24(J+1)≤12e. Thus log₂ U(e)≤0.06e+64+log₂(12e)≤0.062e+64 (the last inequality holds at 10000 and its right side grows faster). But Rhin and the cycle identity give x<2^9 U(e)^14.3/3, whereas
```
9+14.3(0.062e+64)=0.8866e+924.2 < e        (e≥10000).
```
Contradiction. No asymptotic error or unknown constant appears.

## Remaining 9,929 bins: exact continued fractions

For an integer e in [71,9999], determine the last convergent denominator q_j of ln3/ln2 no greater than U(e), and its successor q_(j+1). Best approximation of the second kind gives |k−a ln3/ln2|>1/(q_j+q_(j+1)) for every 0<a≤U(e). Consequently the cycle identity would force
```
U(e)(q_j+q_(j+1)) > 3 ln2 x > 2^(e+1).
```
The replay below gives the opposite inequality for every bin, with at least a 34-bit margin by the reported bit-length measure. Logarithms are enclosed using the positive atanh series, not floating-point CF extraction. For B=1800, sum i=0,...,B of 2/( (2i+1) b^(2i+1)), where b=3 gives ln2 and b=2 gives ln3. Take the floor of each term times 2^B: the cumulative roundoff is <B+1 units, and the geometric tail <1 unit, so the upper endpoint lo+B+3 is valid. Endpoints ln3_lower/ln2_upper and ln3_upper/ln2_lower yield the same first 520 partial quotient digits, through 893-bit denominator. The largest queried U is at most 647 bits. The Euclidean extraction stops at the first disagreement; no later digit is used.

```javascript
function logbounds(base,B){let S=1n<<BigInt(B),p=BigInt(base),step=p*p,lo=0n;for(let i=0;i<=B;i++){lo+=(2n*S)/(BigInt(2*i+1)*p);p*=step}return [lo,lo+BigInt(B+3)]}
let [l2,h2]=logbounds(3,1800),[l3,h3]=logbounds(2,1800)
function cfden(n1,d1,n2,d2){let qs=[],q0=1n,q1=0n;while(d1&&d2){let a=n1/d1,b=n2/d2;if(a!==b)break;let q=a*q1+q0;qs.push(q);[q0,q1]=[q1,q];[n1,d1]=[d1,n1%d1];[n2,d2]=[d2,n2%d2]}return qs}
let qs=cfden(l3,h2,h3,l2);
function U(e){let J=Math.ceil(10*(e+4)/27),A=Math.min(...[[31,6],[179,30],[389,63]].map(([q,c])=>Math.ceil((J+1)/q)*c));return 24n*BigInt(J+1)*(1n<<BigInt(A))}
let fail=[],minmargin=100000,which=null,ptr=0;for(let e=71;e<10000;e++){let u=U(e);while(qs[ptr+1]<=u)ptr++;if(ptr+1>=qs.length){fail.push([e,'cf short']);break}let v=u*(qs[ptr]+qs[ptr+1]);let rhs=1n<<BigInt(e+1);if(v>rhs)fail.push([e,String(u)]);let margin=e+1-v.toString(2).length;if(margin<minmargin){minmargin=margin;which=e}}text({cfcount:qs.length,lastbits:qs.at(-1).toString(2).length,fail:fail.slice(0,20),numfail:fail.length,minmargin,which,U71:String(U(71)),U9999bits:U(9999).toString(2).length});
```
Executed result: 520 common CF digits; no failures; smallest bit margin 34 at e=78; U(71)=44544. All arithmetic in the actual CF and comparison is BigInt. The small J and ceiling operations are exact with integers by replacing ceiling(n/d) with floor((n+d−1)/d); all values here are far below 2^53.

To reproduce the three approximation certificates using the same ln bounds, take (2l3−3h2)/(h3−l2) and (2h3−3l2)/(l3−h2) as lower and upper interval endpoints for α/L (all numerators and denominators positive); cross-multiply with each p/q ± its listed error. The floor counts above then follow by integer arithmetic.

This closes the finite-minimum gap for K=3.2. The [2018 Bondareva–Luchin–Salikhov bound](https://www.mathnet.ru/php/archive.phtml?jrnid=cheb&option_lang=eng&paperid=619&wshow=paper), Theorem 1, together with the sharp language exponent, gives the much stronger *asymptotic* threshold K<3·3^(1/5.116201)≈3.718589 but does not supply an explicit H0 in its statement. The all-minimum result here deliberately uses the older, fully explicit established estimate. No assertion of an optimal peak ratio or global Collatz follows.
