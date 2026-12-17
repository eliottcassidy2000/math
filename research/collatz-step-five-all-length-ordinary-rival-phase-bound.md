# An all-length marked-phase bound for ordinary Collatz rivals at step five

The [finite phase census](./collatz-step-five-chord-ordinary-join-sharp-24-and-phase-mass.md) can be replaced with a **uniform bound at every reverse budget**, keeping the exact +1 carry. Let n≥100 be a depth-64 survivor seed, and y=(81n+85)/32 its step-five landing. On the ternary address space of n, the union of cylinders that can permit ANY fresh first crossing from y to a source smaller than n is contained in a set of Haar measure **<0.004498**. On the square-chord root q with n=(32q²−85)/113, the corresponding bound is **<0.1180**. These are bounds on a covering set of ternary addresses, not an assertion about natural density for an unbounded stopping time. For each finite budget they give genuine upper bounds on its residue fractions.

## Discounted first crossing, with the carry

Write N=n+1 and w=height+1. Then w starts at (81N+36)/32. The inverse maps are E(w)=2w−1 and O(w)=2w/3 on its integral branch. For a first crossing below N, each pre-crossing E begins at w≥N, hence multiplies height by at least 199/100. Each O has factor 2/3 exactly. Thus any actual crossing has a prefix whose product of these lower multipliers, starting at 81/32 relative to N, is <1. The first two reverse moves are necessarily even: freshness forces the first, and the next odd inverse is not integral mod 3. With only four odd inverses and at least two even moves, the lower ratio is >1, so no first crossing occurs before the fourth odd move.

Beyond the fourth O, a valid word has a cylinder of measure 3^(4−s), where s is its number of odd inverses. The even child keeps the same measure, and the odd child costs one extra ternary digit, exactly dividing its cylinder measure by 3. Give each live node the weight “its cylinder measure times its lower height ratio to the power −3/2.” For E the ratio discount is at most 9/25; for O the combined discount, including the cylinder weight, is at most 5/8. Their sum is strictly less than 1. At a stopped first surrogate crossing the weight is at least the measure. Consequently the sum of the weights of all stopped words over every depth is bounded by the total initial weight of the forest at the fourth O; a union can only be smaller. This charges even the finite-only, carry-assisted receipts, since the surrogate was a true lower bound until first crossing.

## Exact forty-state initial charge

For n-domain residues, before the fourth O write the unshifted reverse source as (81·2^L n+B)/(32·3^s). With b=B/3^s reduced mod 3^(4−s), E maps b to 2b and O is possible iff 2b−32≡0 mod 3, then maps b to (2b−32)/3. Start just after the forced first E, with b=170, s=0. Compute F(s,b), the sum of z^(remaining length) over words stopping at the fourth O, with z=9/25. At each stage sum geometric waiting times of E, then advance by one O. Doubling has period dividing 2·3^(3−s) mod 3^(4−s), so every infinite waiting series is exact. Initially the height reciprocal factor is at most 1/4. Replace each of the four discounted O steps by its factor upper bound 15/8, and include the first forced E factor z. The total upper bound is (1/4)(15/8)^4 z^(−3)F(0,170 mod 81) < 0.004498.

Finally, on q with v₃(q)=v<3, the map q↦(32q²−85)/113 has pushforward density at most 2·3^v relative to Haar measure in n. The part with v₃(q)≥3 has total measure 1/27. Thus the chord-root bound is 1/27+18·0.004498; using the unrounded fraction gives <0.1180. The dyadic class and q mod 113 are independent CRT constraints at every finite ternary precision.

```js
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
const rat=(a,b)=>{const g=gcd(a,b);return[a/g,b/g];};
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d),mul=([a,b],[c,d])=>rat(a*c,b*d);
const memo=new Map();
function F(s,B){
 if(s===4)return[1n,1n];
 const M=3**(4-s),T=2*3**(3-s),key=s+":"+B;
 if(memo.has(key))return memo.get(key);
 let z=[0n,1n],b=B;
 for(let e=0;e<T;e++){
  if((2*b-32)%3===0){const m=M/3,x=F(s+1,((2*b-32)/3%m+m)%m);z=add(z,mul(x,[9n**BigInt(e+1),25n**BigInt(e+1)]));}
  b=2*b%M;
 }
 z=mul(z,[25n**BigInt(T),25n**BigInt(T)-9n**BigInt(T)]);memo.set(key,z);return z;
}
const z=mul(F(0,170%81),rat(15n**4n*25n**3n,4n*8n**4n*9n**3n));
const bound=add([1n,27n],mul([18n,1n],z));
if(z[0]*1000000n>=4498n*z[1]||bound[0]*1000n>=118n*bound[1]||memo.size!==40)throw Error("bound");
console.log(z.map(String),bound.map(String));
```

This bound uses the single marked fifth landing. It cannot rule out any of the other landings or a later drop on the original orbit.
