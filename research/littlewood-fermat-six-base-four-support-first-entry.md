# F₆ antipodal cube: exact base-four first entry and mixed CRT packing

Extends the [F5 support-packing criterion](https://github.com/eliottcassidy2000/math/commit/48d4c52564f77357f9802ffb793ce79ac20d938a) and the [fixed-eight-digit Fermat norm criterion](https://github.com/eliottcassidy2000/math/commit/efb6e913fabd452fe73548d06f25affdf4ce1961). Let M=F6=2^64+1=pq, p=274177, q=67280421310721. Both factors prime (certificate below). For B^n=M−1, use the common-lift antipodal n-bit cube. A CRT coordinate varying modulo one prime must use signed digit differences divisible by the other prime; independent varying CRT coordinates must occupy disjoint physical digit supports, and such supports suffice for a joint lift.

## Base four: first entry exactly 274176, with 128 named two-value choices

Here n=32. A signed difference is P(4), coefficients −1,0,1, with |P(4)|≤(4^32−1)/3. For the small-p sector, enumerate the 91,392 positive multiples of q up to this cap. Balanced base-four extraction is unique: residue 0→0, 1→1, 3→−1, and 2 rejects the integer; subtract the digit and divide by four. Keep exactly 32 places with no remainder. Include reflections.

The exhaustive result is **128 nonzero signed differences**, two full negacyclic orbits of length 64 with respective support weights 17 and 20. Representatives are

    67q:   -1,1,0,1,-1,1,-1,-1,-1,-1,1,0,0,-1,0,1,-1,0,1,-1,0,1,0,0,0,0,1,0,0,0,0,0
    1089q:  1,0,0,1,1,1,1,0,1,1,1,0,0,-1,1,-1,0,1,-1,1,1,-1,1,1,0,1,0,0,1,0,0,0

All 128 anchored differences are mutually digit-incompatible: all 8,128 unordered pairs contain at least one opposite-sign coordinate. Hence the small sector image cap is exactly two. A nonconstant anchored binary-valued function on F_p has canonical polynomial degree p−1, by summing its nonzero normalized values over the p inputs. Every nonempty subset of the p−1 nonzero inputs gives one such function.

The large-q sector cannot compete at this degree. Its image cap is ≤2^23: fix any 23 high bits, and the 9 low-bit contribution ranges in [0,(4^9−1)/3]=[0,87381], width smaller than p, so at most one low word per residue modulo p. Any nonconstant degree-d polynomial over F_q has at least q/d distinct values. For d≤p−1, q/d>2^23. Thus the large sector is constant through this degree (for binomial polynomials the factorial denominators are units modulo q through this range). A low-degree mixed variation is also ruled out.

Therefore the **first nonconstant common-lift polynomial phase of F6 in radix4 is degree p−1=274176**, and the exact anchored nonconstant count there is 128(2^274176−1). This is the direct F6 continuation of the F5 base-four degree-640 theorem, but the small-sector orbit structure has doubled.

## Unlike F5, F6 permits both prime sectors simultaneously in radix4

We now condition on a nonzero small-sector signed difference; its support must remain disjoint from every large-sector variation. On its complement enumerate all binary words, grouped by residue modulo p. Since negacyclic rotation and global sign change induce bijections of the binary masks (rotate, complement the wrapped bit), it suffices to test the two orbit representatives.

- Small support 17: 15 free positions, quotient-fiber histogram {"1":26326,"2":2794,"3":274,"4":8}, maximum 4, signed nonzero differences 60, minimum new support 6.
- Small support 20: 12 free positions, quotient-fiber histogram {"1":4080,"2":8}, maximum 2, signed nonzero differences 2, minimum new support 9.

Thus both sectors can genuinely vary. Their joint image has maximum size **8** (2×4), attained in a weight-17 complementary chart; the weight-20 chart caps it at 4. This uses the exact support-packing product condition, not the sum of individual global image caps. At degrees above the small-sector first entry, CRT polynomial interpolation allows choosing arbitrary named functions on each prime field into these disjoint cube supports. The exact first *joint* degree is not established.

## Base sixteen: only the large sector survives

For B=16 and n=16, enumerate all 65,536 binary words. Against the modulus q there are no collisions whatsoever, so the small-p sector cannot vary at any degree. Modulo p the fiber histogram is
```
size:       1       2      3    4
count:  42816    8448   1728  160
```
The corresponding 160 nonzero signed differences have minimum support 7. Maximum image size four; every four-point fiber lies in one of two affine types over F_q, with canonical normalized representatives (up to field translation and nonzero scalar)
```
0,1,12353291467773,67017607164977     (32 fibers)
0,1,15184175702330,61782799335916     (128 fibers)
```
None is a parallelogram, and neither contains a three-term arithmetic progression. Thus the simpler Gaussian-square or quadratic-character sharp constructions do not transfer merely from the image count four. Degree ≥ceil((q−1)/3)=22426807103574 follows from the first four field moments (for d below this threshold a 4-point support has invertible four-moment Vandermonde, forcing constant); degree q−1 is attainable by a two-level indicator. The exact first degree is open.

At B=256,65536,2^32 (n=8,4,2), every binary word is distinct modulo both factors in the integer census. This agrees with the factorization-free fixed-cube rigidity theorems.

## Primality and reproducibility

The product p*q is exactly 2^64+1. A recursive Lucas witness certificate, listing prime, primitive-order witness, and complete factorization of prime−1:
```
67280421310721  3   2^8 * 5 * 47 * 373 * 2998279
2998279         3   2 * 3^2 * 166571
166571          2   2 * 5 * 16657
16657           5   2^4 * 3 * 347
347             2   2 * 173
173             2   2^2 * 43
43              3   2 * 3 * 7
7               3   2 * 3
3               2   2
5               2   2^2
373             2   2^2 * 3 * 31
31              3   2 * 3 * 5
47              5   2 * 23
23              5   2 * 11
11              2   2 * 5
274177          5   2^8 * 3^2 * 7 * 17
17              3   2^4
```
Each row checked modularly: g^(p−1)=1 and g^((p−1)/ell)≠1 for every prime ell listed. Induction from 2 proves witness has order p−1 and hence p prime.

Minimal replay for the main signed support list:
```js
const p=274177n,q=67280421310721n,cap=(4n**32n-1n)/3n;
let D=[];
for(let j=1n;j*q<=cap;j++){
 let x=j*q,word=[],ok=true;
 for(let i=0;i<32;i++){
   let r=(x%4n+4n)%4n,d=r===3n?-1n:r;
   if(d===2n){ok=false;break}
   word.push(Number(d));x=(x-d)/4n;
 }
 if(ok&&x===0n)D.push(word,word.map(x=>-x));
}
const compatible=(a,b)=>a.every((x,i)=>x*b[i]!==-1);
let c=0;for(let i=0;i<D.length;i++)for(let j=0;j<i;j++)if(compatible(D[i],D[j]))c++;
console.log(D.length,c); // 128,0
for(let weight of [17,20]){
 let d=D.find(a=>a.filter(Boolean).length===weight);
 let vals=[0n];
 for(let i=0;i<32;i++)if(d[i]===0)vals=vals.concat(vals.map(x=>x+4n**BigInt(i)));
 let groups=new Map();
 for(let v of vals){let r=v%p;groups.set(r,(groups.get(r)||0)+1)}
 let hist={};for(let v of groups.values())hist[v]=(hist[v]||0)+1;
 console.log(weight,hist);
}
```

Archive connections: [641 aliquot/Collatz receipt clock](https://github.com/eliottcassidy2000/math/commit/63142ef74c75260e34b7692abaa0f969096572c2), [negacyclic Gaussian completion ranks](https://github.com/eliottcassidy2000/math/commit/71741fefa6680cd6665e3cbbfadc52237cbbbc34), and [Fermat square-window active digits](https://github.com/eliottcassidy2000/math/commit/1fd8d6dc1fd60c2e22592c4c00f9bba2b8e752d9). No Fermat-prime cutoff or pi approximation has been proved.
