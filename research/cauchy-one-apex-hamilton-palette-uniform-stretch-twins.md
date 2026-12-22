# Uniform-stretch twins for Hamilton counts and the two-shore palette

2026-12-22. [Gauss's opposite one-apex staircase order](https://github.com/eliottcassidy2000/math/commit/aab2f967d96a738ba6d26b611216dc4e9076dce5) gives sharp extrema, and [Cauchy's singleton cyclic-chain actual-J reconstruction](https://github.com/eliottcassidy2000/math/blob/bf95c098411f669eee9a18effa7d977eb24ebe98/research/cauchy-actual-j-singleton-cyclic-chain-blowup-reconstruction.md) settles that extreme family. Here we find a different obstruction to trying to reconstruct the entire staircase from both scalar enumerators. **There are nonisomorphic, nonconverse, strong one-apex tournaments of every order 17k+1, k≥1, having the same H and F.** In fact they agree at every future uniform stretching, not merely one size.

## 1. Full distance and height registers

A strong one-apex word b begins with 1 and ends with 0, and has p ones and z zeros. Let I_d count the named inversion pairs 1...0 at distance exactly d. Let Z_h count zeros whose height h is (#zeros strictly before) + (#ones strictly after). Write I(X)=sum_d I_d X^(d−1), Z(X)=sum_h Z_h X^h. The earlier formulas give
    H=2+adj01+I(2), F=2^p+Z(2).
Since b begins 1 and ends 0, adj01=I_1−1. Stretch a word by replacing each of its letters with k identical copies. Put X=2^k. Each original inversion of distance d contributes (X−1)^2 X^(d−1): choose both offsets in their respective k-blocks and sum the dyadic distance weights. The adjacency-01 count is unchanged. Each old zero of height h becomes a row with exponents kh,kh+1,...,kh+k−1. Consequently
    H_k=2+I_1−1+(X−1)^2 I(X),
    F_k=X^p+(X−1) Z(X).
These are exact polynomials in the scale X, not only asymptotic models.

For words with the same p,z, equality of both counts at every positive integer k is **equivalent** to equality of both full polynomials I and Z. The forward implication follows by subtracting the displayed polynomials evaluated at infinitely many distinct X=2^k; H's constant adjustment cannot cancel a nonzero (X−1)^2 factor as a polynomial. The reverse implication is immediate. Thus the correct strong signature is (p,z,I,Z), not a single numerical H or palette count.

## 2. Explicit first robust collision

Use b=10001101010110010 and c=10010011100101010. Both have p=8,z=9. Their common inversion vector at distances 1..16 is
    (6,4,4,3,3,3,2,2,3,2,1,1,1,1,0,1).
Their common height polynomial is
    Z(X)=2X^7+6X^8+X^9.
The common base numbers are H=50509,F=2560. The uniform stretch formulas prove equality for all k; direct independent BigInt summation of the two scalar formulas checked every k=1..32.

They are nonisomorphic even after forgetting the marked apex. Each word has two vertex-disjoint ordered inversion pairs, for example the pairs from positions 1 to 2 and 5 to 7 for b, and 1 to 2 and 4 to 5 for c. (In c, position 5 is zero; in b, position 7 is zero.) Each pair with the apex makes a directed triangle. Therefore deleting any single chain vertex leaves a directed triangle; the apex alone deletes all cycles. This remains true after stretching. An isomorphism must send this unique apex to the apex, hence it sends the uniquely ordered transitive chain to itself position by position: the distinct words cannot be isomorphic. A converse would exchange the number of apex wins and losses, whereas p=8k,z=9k for both. Thus they are not converse either. The two scalar measurements, even at all uniform scales, do not recover the actual tournament.

## 3. Exact finite first-hit checks

For fixed p,z there is no scalar (H,F) collision beyond reverse-complement equivalence before chain length 13. At length 13 two collisions modulo converse are
    1001010011000, 1011010000010  (p,z,H,F)=(5,8,4293,432)
    1101010110000, 1110101000100  (p,z,H,F)=(6,7,6479,232).
They are not claimed to survive all stretches. The full strong signature has no non-converse collision through chain length 16. At length 17 the complete bank of 32768 words gives 32760 distinct signatures and precisely eight unordered non-converse pairs (four pairs modulo converse). The two displayed robust words are one of them.

This finite minimality is within the stated strong marked one-apex class at fixed p,z; it is not minimality over all tournament classes or unrestricted H,F collisions. The all-k family theorem does not depend on the minimality enumeration. For Chan–Pak this identifies a genuine replica family but does not itself realize any missing path counts: same H does not create a new H value. For A000568 it is an explicit nonisomorphism family that survives increasingly rich scalar readouts.

## 4. Three archive splices

- [Session 286 cyclic homometry/replica cancellation](https://github.com/eliottcassidy2000/math/commit/9d8a2ee20f739c6111a89cc85efd0a40d9bf7aab): equal interface twins cancel common interactions. Here we first identify twins at the level of the complete inversion-distance polynomial and a distinct height polynomial.
- [Binary uniform substitution two-clock source](https://github.com/eliottcassidy2000/math/commit/3312ce45dcf06a975cb3449250f141ce772e1146): retain the position and actual multiplier coordinates before substitution. The present length-k expansion separately transforms the inversion and palette clocks, and the factors (X−1)^2 and (X−1) are exact.
- [Shared-fold height-histogram inverse](https://github.com/eliottcassidy2000/math/commit/2aaf5998d70ebbdb2e62dcd172d50d1a34373a03): a numerical readout can lose height multiplicities, and a whole exact histogram is a stronger observable. The two twins already coincide at that stronger level while their named words and tournament scores differ.

## Reproduction

```js
function signature(s){let n=s.length,p=0,zeros=0,ones=0,I=new Int16Array(n),F=new Int16Array(n);for(let i=0;i<n;i++)p+=s[i]==='1';ones=p;for(let i=0;i<n;i++){if(s[i]==='1')ones--;else{F[zeros+ones]++;zeros++;for(let j=0;j<i;j++)if(s[j]==='1')I[i-j]++}}return [p,[...I].join(','),[...F].join(',')].join('|')} function rc(s){return [...s].reverse().map(x=>x==='0'?'1':'0').join('')} function scan(m){let seen=new Map();for(let j=0;j<2**(m-2);j++){let s='1'+j.toString(2).padStart(m-2,'0')+'0';let key=signature(s);if(seen.has(key)&&s!==rc(seen.get(key)))return {m,u:seen.get(key),v:s,key};seen.set(key,s)}return {m}}
for(let m=3;m<=16;m++)if(scan(m).u)throw Error("early strong collision");
console.log(scan(17));
function vals(b){let m=b.length,p=b.reduce((a,x)=>a+x,0),z=m-p,H=2,F=2**p,zeros=0,ones=p;for(let i=0;i<m;i++){if(b[i])ones--;else{F+=2**(zeros+ones);zeros++;for(let j=0;j<i;j++)if(b[j])H+=2**(i-j-1);if(i+1<m&&b[i+1])H++}}return [p,z,H,F]} function get(m){const seen=new Map(),pairs=[];for(let k=0;k<2**(m-2);k++){let s='1'+k.toString(2).padStart(m-2,'0')+'0';let a=vals([...s].map(Number)),key=a.join(',');if(seen.has(key)&&s!==rc(seen.get(key))){pairs.push([seen.get(key),s,a]);if(pairs.length>=10)break;}else seen.set(key,s)}return {m,pairs}}
for(let m=3;m<=12;m++)if(get(m).pairs.length)throw Error("early scalar collision");
console.log(get(13));
```

Complete length-17 bank and direct stretch replay:
```js
function census(m){const seen=new Map(),pairs=[];for(let k=0;k<2**(m-2);k++){let s='1'+k.toString(2).padStart(m-2,'0')+'0',key=signature(s),before=seen.get(key)||[];for(const t of before)if(s!==rc(t))pairs.push([t,s]);before.push(s);seen.set(key,before)}return {m,pairs,classes:seen.size,words:2**(m-2)}}
const bank=census(17); if(bank.classes!==32760||bank.pairs.length!==8)throw Error("bank"); console.log(bank);
function vf(s){let p=[...s].filter(x=>x==="1").length,ones=p,z=0,F=2n**BigInt(p),H=2n;for(let i=0;i<s.length;i++){if(s[i]==="1"){ones--;continue} F+=2n**BigInt(ones+z);z++;if(s[i+1]==="1")H++;for(let j=0;j<i;j++)if(s[j]==="1")H+=2n**BigInt(i-j-1)}return [H,F].join(",")}
for(let k=1;k<=32;k++){let a=[..."10001101010110010"].map(x=>x.repeat(k)).join(""),b=[..."10010011100101010"].map(x=>x.repeat(k)).join("");if(vf(a)!==vf(b))throw Error("stretch")}
```
