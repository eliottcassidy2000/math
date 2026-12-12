# Balanced rim clocks triple the logarithmic-square Hamilton lower bound

Let H_t be the directed Hamiltonian-path count of the physical Rule 30 fold on 2t+1 vertices in [Euclid's construction](https://github.com/eliottcassidy2000/math/commit/3db8ce0df87fa6d7a7527ecb8ff01e9b9b10daaa). Then, for an absolute constant C and all sufficiently large t,

    log₂ H_t ≥ 3(log₂ t)² − C log₂ t.

The improvement over the preceding coefficient 1 comes from **how many times each bit occurs during its period**, not from improving the individual worst period bound. The exact finite certificate at t=2^20 gives H_t≥2^1504 using 43 negative radii.

## 1. Two jump clocks produce three dense ports

Use B_s(a)=R_s(s−a), with B_s(j)=0 for j<0 and B_0(0)=1 the sole nonzero initial bit. As in Euclid's note,

    B_(s+1)(a) XOR B_s(a) = B_s(a−1) OR B_s(a−2).

Let p_a be the period of the prefix through a. The triangular recursion implies p_a∈{p_(a−1),2p_(a−1)}: after one period of the predecessors their parity either preserves or flips the new coordinate. These are pure periods from time 0. Call a a jump if its prefix period doubles.

* At a jump, the two halves of the bit word are complements, so either bit has density exactly 1/2 in its period.
* If a−1 is a jump and a is not, then at least half the steps in the period toggle bit a: every time with B_s(a−1)=1 contributes. In a cyclic binary word the number of transitions is at most twice the smaller symbol count. Hence both symbols have density at least 1/4 at this first plateau coordinate.
* There are no three consecutive jumps once the first of those jumps has new period at least 4. To see this, suppose a−1 and a jump consecutively and put P=p_(a−1)≥4. The forcing of bit a+1 over its preceding prefix period 2P is the OR of bit a and bit a−1. Pair time s with s+P. Bit a complements and bit a−1 repeats, so the two OR values have XOR 1 exactly when B_s(a−1)=0. There are P/2 such times in one half, an even number. Thus the new coordinate a+1 does not double. Initial p_1=p_2=2 is harmless.

Each prefix returns to its initial bit at time p_a, but bit a≥1 first becomes 1 exactly at time ceil(a/2). Before that time it is outside the light cone; at that time it is the left edge or the second bit from the left, both 1 (the second bit is updated from an outside zero and the previous left-edge 1). Therefore p_a>ceil(a/2), so the periods are unbounded. In particular the j-th jump exists; its radius a_j has p_(a_j)=2^j and a_j≤2(2^j−1).

Select the first d=floor(log₂ t)−5 jumps. Group consecutive jump indices into disjoint pairs (a_1,a_2),(a_3,a_4),…. If the two radii have a gap, also select the first plateau radius just after the smaller radius. If they are adjacent, select the plateau radius immediately after the larger radius, forced by the no-three-jumps rule. At most the very first pair needs to be discarded in this counting argument. All these extra choices are distinct, have both symbols of density at least 1/4, and have period no greater than the larger jump period in their respective pair. The bound on a in terms of p_a puts every selected radius at most t/16. So there are K≥(3/2)log₂ t−O(1) selected radii, each with period≤t/32 and both bits of density≥1/4.

## 2. From dense clocks to paths

For each selected left radius a, choose a right radius b from [ceil(t/4),floor(t/2)] on which B_b(a)=1, and one c from [ceil(3t/4),t] on which B_c(a)=0. Every entire period within either interval has at least one quarter of each symbol. The period bound and interval length leave at least t/32 eligible vertices in either interval for large t. Process the K selected left radii in any fixed order and exclude previous right choices; at least t/64 choices per interval per radius remain.

By the literal fold orientations, each choice gives a triangle −a→+b→+c→−a. Right vertices are all distinct across triangles and the intervals distinguish the two roles. Thus the resulting collections are counted injectively, at least (t/64)^(2K) of them. The [Grinberg–Stanley odd-cycle identity](https://arxiv.org/abs/2307.05569) contributes 2^K per collection to H_t and all other collections have nonnegative weight. This proves the stated coefficient. It is a lower bound, not an exact growth scale, an exact attainable count in the Chan–Pak spectrum, or any claim about the central Rule 30 column.

## Finite check and archive inputs

At t=2^20 direct bitwise evolution of the first 44 rim bits counts eligible partners for radii 1 through 43 in both intervals. The smallest raw one and zero counts in those intervals, over these radii, are 98,304 and 130,049 respectively. Subtracting i−1 for the already used vertices at radius i and multiplying with the odd-cycle weight gives the stated exponent 1504. Prefixes up to p_43=2^18 also check the exact half- and quarter-density rules.

* [Chebyshev trisection and the two cusp ends](https://github.com/eliottcassidy2000/math/commit/2dccc2d101844b69bb92f89a791bba4dd9031a9b) suggested testing a marked triple of neighboring clock states rather than pooling them.
* [Weighted Hadamard switch samples](https://github.com/eliottcassidy2000/math/commit/db80671cd3c650c7b707c563f24593c83023acfe) suggested treating half-period pairings jointly.
* [Per-component Watson remainder](https://github.com/eliottcassidy2000/math/blob/2472660ac7fe9e6dce3d37b810872b832c15dea0/01-canon/theorems/THM-1665-the-per-component-watson-lemma-and-its-gauge-invariance.md) suggested charging the loss for each periodic component via its end segments only.

```js
const t=2**20,k=43;
let lo=1,hi=0;const E=Array(k+1).fill(0),F=E.slice(),P=E.slice(),O=E.slice(),A=E.map((_,i)=>i<31?(2**(i+1)-1)>>>0:0xffffffff);P[0]=1;
let next=1;const pmax=2**18;
for(let s=1;s<=t;s++){
 const L=lo,H=hi;lo=(L^((L<<1)|(L<<2)))>>>0;hi=(H^((H<<1)|(H<<2)|(L>>>31)|(L>>>30)))>>>0;
 const a=s>=t/4&&s<=t/2,b=s>=3*t/4;
 const ret=i=>((lo&A[i])>>>0)===1&&(i<32||(hi&(2**(i-31)-1))===0);
 while(next<=k&&ret(next))P[next++]=s;
 const bit=i=>i<32?(lo>>>i)&1:(hi>>>(i-32))&1;
 if(s<=pmax)for(let i=1;i<=k;i++)if(!P[i]||s<=P[i])O[i]+=bit(i);
 if(a||b)for(let i=1;i<=k;i++){
   const z=bit(i);if(a)E[i]+=z;if(b)F[i]+=1-z;
 }
}
let count=1n<<BigInt(k),chosen=0;
for(let i=1;i<=k;i++){
 if(!P[i]||P[i]>pmax)throw Error("period");
 if(P[i]>P[i-1]){
  if(O[i]*2!==P[i])throw Error("doubling balance");
  if(i>1&&P[i-1]>P[i-2]&&P[i-1]>=4&&i<k&&P[i+1]!==P[i])throw Error("triple");
 }else if(i>1&&P[i-1]>P[i-2]&&4*Math.min(O[i],P[i]-O[i])<P[i])throw Error("plateau quarter");
 if(Math.min(E[i],F[i])<=i-1)throw Error("no partner");
 count*=BigInt(E[i]-i+1)*BigInt(F[i]-i+1);
}
console.log([count.toString(2).length-1,Math.min(...E.slice(1)),Math.min(...F.slice(1)),P]);
```
