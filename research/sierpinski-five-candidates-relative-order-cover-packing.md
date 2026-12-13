# Relative-order obstructions to covering the five smaller Sierpiński candidates

An odd k is Sierpiński if k·2^n+1 is composite for every positive n. As listed by [PrimeGrid's project record](https://www.primegrid.com/forum_thread.php?id=1647&nowrap=true), the remaining candidates below 78,557 are 21,181; 22,699; 24,737; 55,459; and 67,607. This note rules out finite fixed-prime covers with too few **large relative orders**. It neither proves that all Sierpiński numbers admit such a cover nor provides a prime that eliminates a candidate.

## The known 78,557 cover

For self-contained comparison, the following residues of n cover every class modulo 36. Each prime divisor is proper because the smallest term with positive exponent is greater than 73. The congruences are verified in the replay.
```text
prime  period  exponent residue
3      2       0
5      4       1
7      3       1
13     12      11
19     18      15
37     36      27
73     9       3
```

## An exact packing test for long relative orders

Fix a progression n=a+mu and D≥1. If
```text
gcd(k·2^(a+mu)+1, ∏_(j=1)^D (2^(mj)−1)) = 1,
```
then no prime divisor p of that term has ord_p(2^m)≤D. Moreover two tested terms with distinct u,u′ satisfying |u−u′|≤D cannot share a prime divisor: such a prime would divide 2^(m|u−u′|)−1. In a putative cover, these tested u therefore demand distinct primes, each with relative order >D (hence absolute order >D as well).

We use D=4096 and the progressions often tested by [PrimeGrid searchers](https://www.primegrid.com/forum_thread.php?id=7935). The lower bound would hold with any chosen progressions, but the replay also independently checks that a is the unique exponent residue mod m avoiding the factors of 2^m−1 for that k. No assumption about all possible prime exponents is needed.

| k | a | m | Distinct primes of relative order >4096 | Additional distinct primes below 4096 | Total lower bound |
|---:|---:|---:|---:|---:|---:|
| 21181 | 20 | 24 | 26 | 4 | **30** |
| 22699 | 46 | 72 | 36 | 3 | **39** |
| 24737 | 7 | 24 | 32 | 4 | **36** |
| 55459 | 10 | 12 | 20 | 3 | **23** |
| 67607 | 3 | 8 | 17 | 3 | **20** |

The extra small primes come from short terms with pairwise disjoint, fully factored odd-prime supports (replay verifies all). To include n=0 in this argument, take n equal to the LCM of the orders of 2 of all primes in a putative finite cover. More generally shift any short witness exponent by that LCM: the covering prime must still divide the same short term modulo p, so disjoint supports force distinct small primes. These cannot be among the long-order primes.

This measures **order**, not just the size of the prime. It is a separate certificate from the [larger prime-size packing using negative exponents](https://github.com/eliottcassidy2000/math/commit/fa05b585edcf12c02f2e474cc8c1466245391cee). Neither type tests the primality of these large witness terms. A finite cover could require still more primes; exclusion of all finite covers would not by itself establish minimality.

## Replay

All work uses exact integer arithmetic. The product test uses modular multiplication and block gcds, avoiding an enormous integer product. Only the displayed witness lists, not the candidate search that found them, are needed to certify the lower bounds.

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function good(k,a,m,u){
 const n=a+m*u,N=(BigInt(k)<<BigInt(n))+1n;
 let t=1n,w=1n;
 for(let d=1;d<=4096;d++){
   t=(t<<BigInt(m))%N;
   w=w*(t-1n)%N;
   if(d%64===0){if(gcd(N,w)!==1n)return false;w=1n;}
 }
 return true;
}
function oddPrimeFactors(s){
 while(s%2n===0n)s/=2n;
 let S=[];
 for(let d=3n;d*d<=s;d+=2n)if(s%d===0n){S.push(Number(d));while(s%d===0n)s/=d;}
 if(s>1n)S.push(Number(s));return S;
}
const data=[
[21181,20,24,[2,7,20,25,26,35,41,46,47,48,52,53,57,73,75,76,85,88,95,96,101,108,117,118,123,125],[0,1,2,4]],
[22699,46,72,[2,6,12,17,19,21,24,26,28,31,32,33,36,41,43,46,48,56,57,62,67,69,76,77,86,88,91,94,96,102,108,109,117,122,123,128],[0,1,2]],
[24737,7,24,[4,5,6,20,25,31,40,41,44,46,49,51,54,55,56,61,64,65,71,74,75,81,86,91,94,99,101,106,111,114,116,119],[1,3,4,7]],
[55459,10,12,[10,13,40,43,48,55,57,58,64,73,78,79,82,84,85,87,99,108,115,124],[0,2,10]],
[67607,3,8,[3,16,61,66,138,166,201,228,256,291,301,318,331,346,466,471,481],[0,3,9]]
];
const C=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
for(const [p,d,a] of C){
 const P=BigInt(p);assert((1n<<BigInt(d))%P===1n,"period");
 assert(((78557n<<BigInt(a))+1n)%P===0n,"cover congruence");
}
for(let i=0;i<36;i++)assert(C.some(([p,d,a])=>i%d===a),"uncovered residue");
const output=[];
for(const [k,a,m,L,B] of data){
 const residues=Array.from({length:m},(_,i)=>i).filter(i=>gcd((BigInt(k)<<BigInt(i))+1n,(1n<<BigInt(m))-1n)===1n);
 assert(residues.join()===String(a),"unique short-panel survivor class");
 assert(new Set(L).size===L.length&&L.every(u=>u>=0&&u<=500&&good(k,a,m,u)),"long-order witness");
 let tally=[];
 for(const n of B){
  const S=oddPrimeFactors((BigInt(k)<<BigInt(n))+1n);
  assert(S.length&&S.every(p=>p<4096&&!tally.includes(p)),"small-prime sets not disjoint");
  tally.push(...S);
 }
 output.push([k,L.length,B.length,L.length+B.length]);
}
assert(output.map(z=>z[3]).join()==="30,39,36,23,20","lower bound values");
console.log(output);
```
