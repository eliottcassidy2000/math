# Two prime clocks on the Collatz–Moore Pell family

Continue the [square-to-Hamming Pell law](https://github.com/eliottcassidy2000/math/blob/5ff409e83bb070ca7c00e9470cfde3d0fe2d96e7/05-knowledge/results/nemenyi_collatz27_moore_row_hamming_elliptic_pell_20261212.md). Let ε=5+2√6 and n_k+s_k√6=(3+√6)ε^k for k≥0. These are exactly the odd Moore sizes for which the shared Pythagorean leg / regular-tournament total row Hamming distance is 3s_k²+1. The first sizes are 3, 27, 267, 2643, 26163. Two independent local clocks of this sequence can be read exactly, and they can be combined without identifying them.

## The ternary exponent skips two

The exact 3-adic valuation is

    v₃(n_k) = 1                            if k≠1 mod 3,
            = 2+v₃(2k+1)                   if k≡1 mod 3.

Thus **no** member is divisible by 9 without already being divisible by 27. The first member divisible by 27 is n₁=27 itself.

For the proof put α=3+√6 and β=3−√6; α/β=ε. Then 2n_k=βε^(−k)(ε^(2k+1)+1). Over Q₃(√6) measure valuation ν with ν(√6)=1, ν(3)=2; ν(β)=1. The unit U=−ε satisfies ν(U−1)=1 but ν(U³−1)=5: ε³+1=486+198√6, and the two summands have valuations 10 and 5. A power coprime to 3 does not change the valuation of U^d−1; after the first cube the valuation is large enough that each further cube increases it by exactly two, by expanding (1+h)³−1. Apply this to odd d=2k+1 and divide ν by two for rational integers. In particular v₃=3 holds at exactly k≡1,7 mod 9.

This sharpens [Heraclitus's Pythagorean 27-clock comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797097819144159) along the *whole* Pell family. Write B=(n²−1)/2. For the unit rotation R=−(B+in)/(B+1) in the Gaussian 3-adic chart, v₃(R−1)=v₃(n), because R−1=−n(n+i)/(B+1) and the other factors are units. Cubing therefore adds one unit of 3-adic valuation. The first precision 3^h where R has order 27 is h=v₃(n)+3. On this family, the 27-state rotation first shows up at h=4 or h≥6, **never h=5**. The three triples with fixed leg 27 are not the same family as this Pell subfamily with variable leg.

## The binary descent clock has exactly two Pell index classes

For distinct k,j, the exact identity is

    v₂(n_k−n_j) = 2 + v₂(k−j) + v₂(k+j+1).

Indeed 2(n_k−n_j)=αε^j(ε^(k−j)−1)(1−ε^(−k−j−1)). In Q₂(√6), v₂(α)=0 and v₂(ε−1)=3/2. An odd power leaves this latter valuation unchanged and squaring increases it by exactly one, since 2h has smaller valuation than h² for v₂(h)>1. This proves the formula, including negative exponent differences by inversion of a unit.

Taking j=1, n_k≡27 mod 2^59 **iff**

    k≡1 or −2 mod 2^57.

The [sharp dyadic descent cylinder](https://github.com/eliottcassidy2000/math/commit/8d2cd2e6a387729eea8c53118ca3b2c1669c5f98) therefore gives infinitely many sizes in this Pell family with first descent at **59 shortcut steps, or 96 ordinary steps**, exactly like the seed 27. This is not a statement about all other Pell indices: another parity cylinder could independently have the same descent time. A direct check of the 59 slopes is in the replay. At every earlier prefix the affine slope 3^{number of odd moves}/2^j exceeds one, and at j=59 it is below one; the first-drop test for 27 consequently extends to every positive representative with the same prefix.

By CRT, to have both 27's 3-adic valuation *exactly three* and its 59-step descent cylinder, take k≡1 or 7 mod 9 and k≡1 or −2 mod 2^57. There are four index classes modulo 9·2^57. This is a precise coexistence result for two independent readings, not an explanation of one by the other or a solution to Collatz.

## Archive echo and replay

The index modulus uses exponent **57**. The [old Moore triple audit](https://github.com/eliottcassidy2000/math/commit/a64a29a233980143ca5df41acf65363abf03d3f0) also has **57**, as a possible degree in the *diameter-two* Moore problem. The two values come from different arithmetic, and this Pell result has no implication for existence of a degree-57 Moore graph.

The replay checks the ternary valuation across 512 indices, every one of their 130,816 pairwise dyadic valuations, six huge modular witnesses, and all first-descent slopes of the actual parity prefix.

```js
const E=(n,s)=>[5n*n+12n*s,2n*n+5n*s];
const val=(n,p)=>{let v=0;n=n<0n?-n:n;if(!n)return Infinity;while(n%p===0n){n/=p;v++;}return v;};
const p3=k=>k%3n===1n?2+val(2n*k+1n,3n):1;
let F=[[3n,1n]];
for(let k=0;k<511;k++)F.push(E(...F[k]));
for(let k=0;k<F.length;k++){
 const [n,s]=F[k];if(n*n-6n*s*s!==3n||val(n,3n)!==p3(BigInt(k)))throw Error("Pell valuation");
 for(let j=0;j<k;j++)
   if(val(n-F[j][0],2n)!==2+val(BigInt(k-j),2n)+val(BigInt(k+j+1),2n))throw Error("dyadic comparison");
}
function pow(j,M){
 const mod=x=>(x%M+M)%M;
 const mul=([a,b],[c,d])=>[mod(a*c+6n*b*d),mod(a*d+b*c)];
 let a=[1n,0n],b=[5n,2n];for(;j;j>>=1n){if(j&1n)a=mul(a,b);b=mul(b,b);}
 return mul(a,[3n,1n]);
}
const B=1n<<57n, M=1n<<59n, Good=[];
for(const k of [1n, B-2n,B+1n,2n*B-2n,2n*B+1n,3n*B-2n])
 if(pow(k,M)[0]!==27n)throw Error("deep representative");else Good.push(String(k));
for(const k of [0n,2n,B-1n,B,B+2n,2n*B-3n])if(pow(k,M)[0]===27n)throw Error("false deep representative");
let x=27n,odd=0,p=1n;
for(let j=1;j<=59;j++){
 if(x&1n){p*=3n;odd++;x=(3n*x+1n)/2n;}else x/=2n;
 if((x<27n)!==(j===59)||(p<1n<<BigInt(j))!==(j===59))throw Error("descent slopes");
}
if(odd!==37||x!==23n)throw Error("ordinary step offset");
console.log({pairChecks:512*511/2,lastOrdinary:59+odd,deepSamples:Good});
```
