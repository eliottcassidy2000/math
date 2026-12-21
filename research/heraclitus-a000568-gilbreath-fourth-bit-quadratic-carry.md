# A000568 and Gilbreath: the fourth normalized bit is a quadratic carry

Start from the [three-bit Coxeter read](https://github.com/eliottcassidy2000/math/blob/58d6d0817a809eeaf9a36494666eb00263b877a9/research/heraclitus-a000568-coxeter-phases-and-three-binary-digits.md), [Euclid's all-sector arrival bit](https://github.com/eliottcassidy2000/math/blob/d7da35c98e42388ed07b1ef885d3fc1f9d61dd19/research/euclid-a000568-every-even-cycle-sector-first-two-bits.md), and [Euler's exact bridge to consecutive prime gaps](https://github.com/eliottcassidy2000/math/blob/0b74944456d26c9ec54c52c07ced5ec92afe11fd/research/euler-a000568-gilbreath-prime-double-pascal-bridge.md). The last result reads each prime phase before propagating; here we ask if phase decoding commutes with a Pascal XOR fold. This is not about the higher bits of the integer absolute-difference triangle, which require comparison information.

For p≥7 prime put j=(p−1)/2 and U=A000568(2p)/2^p. Write x_i for the bits of j and b_i for those of U. Then
```
b_0 = x_0
b_1 = x_1
b_2 = x_2 ⊕ x_0 ⊕ x_1
b_3 = x_3 ⊕ x_0 ⊕ x_2(1 ⊕ x_0 ⊕ x_1).
```
Thus the first three bits are related by an invertible linear change, which commutes with each Pascal XOR fold. The fourth is the first quadratic carry. The forward and inverse changes both have exactly one indicated binary product; the higher signed absolute-difference read is not replaced by either.

## Short Burnside derivation

Modulo 16 only the two-cycle sector can contribute at 2p: the leading bit of the four-cycle sector is phi(2p−2)/2 mod 2 in position 3, and this is zero since 2p−2 is a multiple of four greater than four. Six or more cycles arrive later. In the two-cycle sector the repeated pair (p,p) has valuation p−2≥5. For distinct lengths a,2p−a with a odd and a<p, all pairs are coprime. The product is constant mod 16 on each class a=1 or 3 mod 4, since adding four changes it by a multiple of sixteen. The two odd inverse weights are 1−4j and 5−12j. There are j smaller lengths overall and k=floor(j/2) in the second class. Hence
```
U = j − 4j² + 4k − 8jk (mod 16).
```
Modulo four the correction divided by four is −x₀+x₁+2x₂+2x₀x₁. Its low and high bits are x₀⊕x₁ and x₂⊕x₀. Adding it at position 2 gives the additional carry x₂(x₀⊕x₁) at position 3, proving the rule.

## The exact obstruction after a fold

At depth d≥1, the active slots are the submasks of d, of size s=2^popcount(d). Write a=x₂ and c=1⊕x₀⊕x₁ as binary words on these slots. The only nonlinear term in the fourth folded tournament bit is the dot product of a and c. With zero folded phase bits, a,c both have even parity. The pairing on the even-weight space has rank s−2: its orthogonal complement in the full space is the all-ones line, which lies in the even space because s is even. Thus after the four XOR summaries have been retained, there are still s−2 independent bilinear directions at zero summaries. Equivalently, with a and c on different sides, deterministic exact one-way recovery on that promise needs and suffices with s−2 additional bits from the a-side: the quotient by the all-ones line gives all distinct row functionals. This is a rank result on the Boolean phase model, not an assertion that consecutive primes realize all imaginable input words.

There is nevertheless a real consecutive-prime collision at d=3. The windows (137,139,149,151) and (227,229,233,239) have identical XOR of their four prime-phase nibbles j, namely zero. Their tournament XOR nibbles are respectively 8 and 0. Thus even on consecutive primes the fourth tournament output cannot be recovered from the four folded phase bits alone. Euler's ordering of operations, decode first then take differences with the appropriate comparison information, does not have this loss.

## The MRB Frobenius frame removes this carry

The bit 1⊕x₀⊕x₁ is precisely the positive quadratic character test [ (2/p)=+1 ]: it is one for p≡1,7 mod 8 and zero for p≡3,5 mod 8. Thus the fourth bit is linear on **each** of the two dyadic character classes, not just on any single class modulo eight. On the nonsquare class it is x₃⊕x₀, and on the square class it is x₃⊕x₀⊕x₂. The two different linear rules produce the bilinear interaction only when labels are mixed. The consecutive-prime witness above is in the unrestricted, mixed tape.

More concretely, use the prime p both as tournament semiperimeter and as a good reduction prime in [Shannon's finite MRB prime-2 frame](https://github.com/eliottcassidy2000/math/blob/e281cfb601daf323122c9d3a7ab84d754500eb51/research/shannon-mrb-maximal-radicals-two-frobenius-frames.md). Wherever the maximal prime-2 MRB packet has a full-cycle return, p≡5 mod 8. Then x₀=0, x₁=1 and b₃=x₃ *before* folding; hence the fourth bit commutes with all XOR depths on any list of these frame primes. General nonsquare lists, p≡3 or 5 mod 8, retain the same linear b₃=x₃⊕x₀ rule. This is an exact use of the same arithmetic guard, not a claim that the filtered list consists of consecutive primes or that it determines the infinite MRB value.

## Independent replay
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv=x=>{x%=16;for(let u=1;u<16;u+=2)if(x*u%16===1)return u;throw Error("nonunit");};
const fold=j=>{const a=j&1,b=j>>1&1,c=j>>2&1;return j^((a^b)<<2)^((a^(c&(1^a^b)))<<3);};
function U(n){let answer=0;const walk=(rem,min,a)=>{if(rem){for(let i=min;i<=rem;i+=2)walk(rem-i,i,[...a,i]);return;}let e=a.length*(a.length-2)/2,den=1;const ns=new Map();
for(let i=0;i<a.length;i++){den=den*a[i]%16;ns.set(a[i],(ns.get(a[i])??0)+1);for(let j=0;j<i;j++)e+=gcd(a[i],a[j])-1;}
for(const m of ns.values())for(let j=1;j<=m;j++){let x=j;while(x%2===0){e--;x/=2;}den=den*x%16;}if(e<0)throw Error("valuation");if(e<4)answer=(answer+2**e*inv(den))%16;};
walk(n,1,[]);return answer;}
const primes=[];for(let n=7;n<=239;n++)if(Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d))primes.push(n);
for(const p of primes.filter(p=>p<=37))if(U(2*p)!==fold(((p-1)/2)%16))throw Error("Burnside "+p);
const windows=[[137,139,149,151],[227,229,233,239]];
for(const [i,ps] of windows.entries()){
 const k=primes.indexOf(ps[0]);if(primes.slice(k,k+4).join()!=ps.join())throw Error("prime adjacency");
 const js=ps.map(p=>((p-1)/2)%16), xor=a=>a.reduce((x,y)=>x^y,0);
 if(xor(js)!==0||xor(js.map(fold))!==(i===0?8:0))throw Error("witness");
}
```
