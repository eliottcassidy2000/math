# The sharp row-129 merger absorbs an entire parity interval

Start from the [finite zero-delay row-129 census](https://github.com/eliottcassidy2000/abstract-structures/blob/1646473f033f5a1b951a741572ed58eb681e9b9a/abstract-concepts/gilbreath-row129-exact-online-16777216.md) and the [prior fixed-ancestry row-238 threshold lemma](https://github.com/eliottcassidy2000/math/blob/00343c997c3cc02a3839cee0104003940661bd21/research/weil-gilbreath-row238-terminal-gap-sharp-threshold.md). At rank 4,692,521 the two endpoint candidates 80,420,269 and 80,420,273 come from the shared endpoint 80,420,117 and terminal half-gaps 76,78. They differ at row 128 but the common left neighbor 1 folds their respective values 0 and 2 to 1.

**The merger is larger than those two tapes.** Freeze the exact prior prime ancestry of 80,420,117 but do not filter the final endpoint by primality or retain its half-gap band. Replace the final half-gap by any positive even g≤78. Then row 129 is still identically 1. There are 39 such positive half-gaps, and 78 is the sharp upper endpoint. Depth 129 is the first depth where the entire family agrees: in particular the gap-76 and gap-78 runs differ at every earlier depth, since they still differ at 128. This is a fixed-ancestry finite theorem, not a claim that all coarse histories at this rank have that ancestry or that the synthetic endpoints are prime.

## Exact transfer rule

For any exact old right diagonal c_0,c_1,…, put f_0(g)=g and f_(r+1)=|f_r−c_r|. Write S_r=Σ_{i<r} c_i. As long as g≥S_r the output is g−S_r, with no reflection. For g≤S_r, the prefix reflection bounds the output by the largest earlier c_i. An ensuing 0/1 tail with T ones sends every incoming height ≤T+1 to a binary value; modulo 2, f_r≡g−S_r. The local prior diagonal here has prefix length 25 with total 25 and maximum 5, followed by 51 unit charges through row 128 and then one more to row 129. Thus the exact profiles (including synthetic g=0) are
```
row 128:  g mod 2      if 0≤g≤76,     g−76 otherwise
row 129: (g−1) mod 2   if 0≤g≤77,     g−77 otherwise
```
Here “mod 2” is the representative 0 or 1. Values at g≥25 use the no-reflection part until the first binary tail reflection. The prefix maximum and enough unit charges handle g<25. The larger terminal gap 80 has row-129 value 3.

## Closing a whole parity interval

A general exact compression avoids testing all 39 marks, and also works on other fixed-ancestry terminals. The fold |x−c| maps any contiguous parity progression {a,a+2,…,b} onto another contiguous parity progression. Every output has the same parity. Consecutive input marks differ by 2 and their output gap is 0 or 2, so the path visits every intermediate mark. Its maximum is max(|a−c|,|b−c|); the minimum is the distance from c to the input progression. Thus two attained values, the extrema after each fold, exactly propagate the terminal readout. Do not merely propagate the images of the original endpoints: the new minimum can be interior.

Each fold is at most two-to-one, so a complete parity interval of m input marks requires at least ceil(log₂ m) folds to collapse. This bound is attained for arbitrary prescribed folding centers: choose an integer midpoint of the current endpoints at each step, which lies on the integers and identifies opposite pairs. For 39 marks the abstract lower bound is six folds. For this particular prime diagonal it takes 129. On a fixed terminal modulus q>2 the same one-interval compression does not work unconditionally: the sign branches land in opposite residues, which coincide only when 2(a−c)=0 mod q. This precisely distinguishes the binary progression register from the odd-prime divisibility register.

The [weighted Brier cuts](https://github.com/eliottcassidy2000/math/blob/942d422d177b3a20a193a06ac1f93265c1b38017/research/lagrange-brier240-mobile-guard-weighted-lower-cuts.md) motivate testing a whole candidate set rather than a single chosen path. The [marked finite wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/6b0fb6778ac7113d4bc729dd104ecb7ddf606da5/abstract-concepts/finite-wheel-gap-word-position-lock.md) explains why the shared ancestry remains a separate mark. The [signed Riesel seam](https://github.com/eliottcassidy2000/abstract-structures/blob/e6a6b9e0d02451bb010f17a98dd630a6193942b2/abstract-concepts/unsigned-cycle-sheets-and-signed-seam-certification.md) gives the complementary warning: an unsigned quotient may retain a binary result but lose the signed information needed for another target.

## Replay

```js
function prime(z){if(z%2===0)return z===2;for(let p=3;p*p<=z;p+=2)if(z%p===0)return false;return z>1;}
const P=[80420117];if(!prime(P[0]))throw Error("anchor");
for(let z=P[0]-2;P.length<141;z-=2)if(prime(z))P.push(z);
P.reverse();let a=P.slice(1).map((p,i)=>(p-P[i])/2),D=[];
for(;a.length;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))D.push(a.at(-1));
const sum=x=>x.reduce((s,y)=>s+y,0);
if(sum(D.slice(0,25))!==25||Math.max(...D.slice(0,25))!==5||
 D.slice(25,129).some(c=>c>1)||sum(D.slice(25,128))!==51||D[128]!==1)throw Error("charges");
let g0=[76,78];for(let i=0;i<128;i++){if(g0[0]===g0[1])throw Error("early merge");g0=g0.map(x=>Math.abs(x-D[i]));}
if(g0.join()!=="0,2")throw Error("witness");
for(let g=0;g<=255;g++){
 let h=g;for(let i=0;i<128;i++)h=Math.abs(h-D[i]);
 if(h!==(g<=76?g&1:g-76)||Math.abs(h-D[128])!==(g<=77?(g+1)&1:g-77))throw Error(g);
}
```
