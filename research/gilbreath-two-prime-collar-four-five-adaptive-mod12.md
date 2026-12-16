# Modulo 12 decides whether a two-prime one-lie collar costs four or five reads

Let p₀ be an odd anchor prime, and suppose exactly two endpoint primes r<s are safe, with r>3 and s<4r/3. The input is an arbitrary prime endpoint q>p₀, not necessarily consecutive. One physical read reports the residue of (q−p₀)/2 modulo a chosen positive modulus, with no modulus repeated and at most one erroneous report. At the smallest feasible aperture C=3s, the sharp budgets are
```
fixed:     6
adaptive:  4 if r ≢ s (mod 12)
           5 if r ≡ s (mod 12).
```
This extends [the four-read collar after 23](ramanujan-gilbreath-prime-residue-fault-multiplicity.md). A genuine consecutive-prime *graft* ending at 3557 realizes the five-read case. These are fault-tolerant decisions among prime candidates, not proofs about which candidate is next.

## Upper bounds and the basic four-read lower bound

In the aperture 3s, the only moduli divisible by a safe prime t are t,2t,3t. No modulus contains both. By the [multiplicity criterion](ramanujan-gilbreath-prime-residue-fault-multiplicity.md), three separately reported multiples of each prime are necessary and sufficient in a fixed bank, and the aperture cannot be reduced even adaptively. The unsafe alternatives for each safe t can match it at *all* moduli not divisible by t. Choose one of the safe primes unchecked by the first probe. With only two further probes it remains confusable with such an unsafe alternative: at each differing answer on the path, choose one of them, spending at most one fault in each hypothesis. Thus at least four reads are needed.

If r≢s modulo 12, the two safe half-gaps differ modulo d for some d∈{2,3}. Start with dr and ds. Their residues modulo d, if equal, give the true route because at most one report is wrong. If it names a candidate, use the other two multiples of that prime and majority-vote the divisibility tests. If it names neither, reject. If the route residues differ, the lie is spent; check both primes with fresh moduli. Worst cost four.

Without a route, start with two r-checks. Two positive answers accept; two negative answers rule out r, so three s-checks suffice. A disagreement spends the lie and leaves one clean check for each prime. Worst cost five.

## The missing fifth read when the route collapses

Suppose r≡s modulo 12. Let M be the lcm of all moduli in the aperture divisible by neither r nor s. Construct two actual unsafe primes U_r and U_s as follows. For U_t, t=r or s, require its endpoint to agree with t modulo 2M, agree with s modulo 2kr for k=1,2,3, and agree with r modulo 2ks for k=1,2,3. All pairwise overlaps between the three groups divide 12, since r,s>3 and neither divides M. The CRT constraints are compatible. The common class is coprime to its modulus: at r use s, at s use r, at every other prime use one of the safe primes distinct from that divisor. [Dirichlet's theorem](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf) supplies arbitrarily large primes in each class, so choose unsafe representatives above p₀ distinct from each other and from the two safe values.

Restrict the reader to those four actual prime inputs (U_r,U_s,r,s). Any allowed query is, up to relabeling its two possible honest residues, either constant or one of
```
R = (0,1,0,1),   P = (0,0,1,0),   Q = (0,0,0,1).
```
Here R is a prime-free routing read, and P,Q are the r- and s-divisibility reads. Proving impossibility even with repeated uses of R,P,Q proves it for all distinct named residues. In this four-hypothesis game no four-read strategy works. A short adversary proof:

* If the first read is R, answer 0. A second R=0 or Q=0 leaves both U_r and r honest, and two more reads cannot separate two honest opposite hypotheses against one lie. On second P=0, U_r is honest and both safe hypotheses have spent their lie. To finish in two reads the third query must distinguish U_r from **both** safe hypotheses: if it agrees with either, the honest unsafe hypothesis can still mimic the last answer. No query does.
* If the first read is P, answer 0 (the Q case is symmetric). A second P=0 or R=1 leaves U_s and s honest. If the second is Q=0, both unsafe hypotheses are honest and both safe hypotheses have spent their lies. Every possible third query agrees on at least one such opposite pair, so again the honest one can mimic the final answer.

Constant reads cannot help. At any query the adversary only needs to return an actual residue corresponding to the displayed bit; allowing other erroneous values cannot weaken the lower bound. This establishes five.

## Actual collar examples

At the anchor 23, the safe set {29,31} has unequal residues modulo 12 and the sharp adaptive budget is four, with cap 93.

For the consecutive-prime interior
```
3527, 3529, 3533, 3539, 3541, 3547, 3557
```
the half-gap tape is (1,2,3,1,3,5). Its earlier adjoining outputs are all ≤1. At its right boundary the companions in inverse order are (1,1,0,0,2,5); the safe band is [0,10], and the only prime endpoints in it are 3559 and 3571. They differ by 12, meet the ratio hypothesis, and give an exact **five adaptive versus six fixed** at aperture 10,713. The next consecutive prime in that finite window is 3559 and is safe. This is a grafted interior with a placed wall rather than a statement about the prime-2 wall.

```js
const P=[3527,3529,3533,3539,3541,3547,3557], anchor=P.at(-1);
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,j)=>j+2).every(d=>n%d);
if(P.some(p=>!prime(p)))throw Error("endpoint");
for(let n=P[0];n<=anchor;n++)if(prime(n)&&!P.includes(n))throw Error("skipped prime");
let a=P.slice(1).map((p,j)=>(p-P[j])/2),C=[];
while(a.length){
 if(a[0]>1)throw Error("earlier wall");
 C.unshift(a.at(-1));a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));
}
let prefix=0;for(const c of C){if(c>1+prefix)throw Error("cutoff");prefix+=c}
const S=[];for(let x=1;x<=prefix+1;x++)if(prime(anchor+2*x))S.push(anchor+2*x);
if(C.join()!=="1,1,0,0,2,5"||S.join()!=="3559,3571")throw Error("graft");
const Q=[[0,1,0,1],[0,0,1,0],[0,0,0,1]];
function wins(d,errors=[0,0,0,0]){
 if(!errors.slice(0,2).some(e=>e<2)||!errors.slice(2).some(e=>e<2))return true;
 if(!d)return false;
 return Q.some(q=>[0,1].every(b=>wins(d-1,errors.map((e,i)=>e+(q[i]!==b)))));
}
if(wins(4)||!wins(5))throw Error("adversary");
```
