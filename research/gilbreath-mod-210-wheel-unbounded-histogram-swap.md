# The wheel through seven still permits an unbounded Gilbreath swap delay

The [mod-thirty alternating construction](https://github.com/eliottcassidy2000/math/blob/e110c0bc04a1af49def73c1a7b20ab7966e85583/research/gilbreath-mod-thirty-delayed-histogram-preserving-gap-swap.md) and [Euler's independent mod-thirty construction](https://github.com/eliottcassidy2000/abstract-structures/blob/8fa28c1844e21b02e3d95044a8de47c4d45ee795/research/gilbreath-mod-thirty-unbounded-histogram-swap.md) both stop at the next wheel. Here is an explicit progression through the prime seven with the whole gap histogram and endpoints still retained.

Start with the true consecutive primes through 2371. For n=191+10752k, k≥0, append n gaps of 210, then 580, 370n+1000 and 420. In the edited tape swap the first 210 and the terminal 420. Every appended label is coprime to 210 and the tapes give the same address at every position mod 210. The leading wall is 1 throughout the unedited tape. In the edited tape the wall stays 1 until gap 370n+1000, when it is exactly **5**. The endpoints and entire integer gap histogram agree, and the first changed gap is always the same one.

## A finite tail test implies the entire progression

For a right-edge state e let fold(e,g) prepend g and then take successive absolute differences. Let D(e)=fold(e,0) after dropping the leading zero. Compute the actual prime-prefix edge E by applying fold to its successive gaps. After two appended gaps, the control and edited states are (210,0,A) and (210,B), respectively. At repeated gap 210 the first header reaches 0; each further old zero is copied and D acts on the remaining tail. After n≥2 gaps the states are therefore

    (210,0^(n−1),D^(n−2)A),   (210,0^(n−2),D^(n−2)B).

The replay below verifies that both tails at step 189 are fixed by D^512, with last entry 1 through the entire transient and cycle. Thus for every selected n, the tails are exactly their n=191 values, and only the zero padding changes. The same code checks the prime-prefix wall independently as part of the new construction.

After gap h=580, the states have initial segments (h,370^n,…) and (h,370^(n−1),…). The rest is fixed. When appending y=370n+1000, the repeated segments are traversed without a sign reversal, with remaining value 420 on the first and 790 on the second. Thus the wall outcomes are independent of n in the selected progression. The finite n=191 check gives the wall pair (1,5); at the preceding gap 580 both had wall 1.

For the final donor on the unedited tape, after reading y and y−580 its folded value is 160. Increasing n by L=10752 inserts L descending entries with step 370 before the old block of such entries. For a pair x,x−370 above the old block, recurrence maps any 0≤u≤370 to 370−u. Since L is divisible by four, all added entries leave the same value 160 at the old checkpoint. The donor wall is 1 at n=191 by replay, and hence on the whole progression. The edited tape has already failed before its terminal gap.

During the block the residue is always 61 mod 210. After h it is 11; after y it is 71, since 370·10752 is divisible by 210. The donor leaves the same residue. Editing adds 210 to intermediate labels and then cancels it at the donor, proving both the common full wheel address and the endpoint identity.

## Certified finite core

```js
const fold=(E,x)=>{const out=[x];for(const z of E)out.push(x=Math.abs(x-z));return out};
const D=E=>fold(E,0).slice(1), eq=(a,b)=>String(a)===String(b);
const sieve=new Uint8Array(2372); const P=[];
for(let p=2;p<=2371;p++)if(!sieve[p]){
 P.push(p); for(let j=p*p;j<=2371;j+=p)sieve[j]=1;
}
if(P.at(-1)!==2371)throw Error("prefix");
let e=[];for(let i=1;i<P.length;i++){
 e=fold(e,P[i]-P[i-1]); if(e.at(-1)!==1)throw Error("prime prefix");
}
const u=fold(e,210),v=fold(e,420);
if(u.at(-1)!==1||v.at(-1)!==1)throw Error("first append");
const U=fold(u,210),V=fold(v,210);
if(U[0]!==210||U[1]!==0||V[0]!==210)throw Error("headers");
let a=U.slice(2),b=V.slice(1),a0,b0;
for(let j=0;j<=701;j++){
 if(a.at(-1)!==1||b.at(-1)!==1)throw Error(["tail",j]);
 if(j===189){a0=a;b0=b}
 if(j===701&&(!eq(a,a0)||!eq(b,b0)))throw Error("period");
 a=D(a);b=D(b);
}
const n=191,h=580,y=370*n+1000,Z=k=>Array(k).fill(0);
const g=fold([210,...Z(n-1),...a0],h), j=fold([210,...Z(n-2),...b0],h);
const w=fold(g,y), z=fold(j,y);
if(g.at(-1)!==1||j.at(-1)!==1||w.at(-1)!==1||z.at(-1)!==5||fold(w,420).at(-1)!==1)
 throw Error("exit");
```

## Archive routes and boundary

- [The all-prime-admissible predecessor tape](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/research/heraclitus_gilbreath_sparse_dyadic_predecessor_delay_admissible_exact_primorial_20261214.md) preserves a different predecessor read and does not impose this true prime prefix, common endpoint and histogram.
- [The Collatz clock phase versus erasure](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/05-knowledge/results/collatz_27_erasure_prime_clock_selector_20261208/README.md) reminds us to align the mod-210 progression and the 512-step tail period as independent requirements.
- [The marked 9/4-style two-halving projective wheel](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/research/marked-two-halving-twin-sandwich-exact-projective-wheel.md) distinguishes a genuine same-frame transition from a residue alias. Here the common wheel read really is exact on the labels, but is blind to the later leading-wall change.

The post-prefix tails are synthetic and need not be prime, much less consecutive. This rules out a finite first-hit cap from the wheel through seven plus these two global tape observables; it does not rule out the wheel through eleven or settle Gilbreath.
