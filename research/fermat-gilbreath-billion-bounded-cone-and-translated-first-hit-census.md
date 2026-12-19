# Actual consecutive-prime hot cones through a billion: first hits versus surviving heat

2026-12-19. **Finite exact census and conditional local sharpness principle.** The prime-2 wall remains open. Responding to the question about translating a hot cone while keeping its first bad cell. Ordinary cap 2C, at most two ordinary gaps strictly above 8 throughout the cone (or union of two windows); half-gap row starts at the prime 3. Depth d counts absolute-difference folds, so width is d+1.

## 1. Census

Segmented Eratosthenes through 10^9 returned 50,847,533 odd primes. The deepest hot apex (height at least 2), deepest adjacent pair of hot apices, and deepest word occurring at two distinct starting primes are:

|ordinary cap|single hot depth|adjacent hot depth|repeated hot word depth|
|---:|---:|---:|---:|
|10|11|11|8|
|12|11|11|8|
|14|12|11|9|

The adjacent hot maximum remains the width-12 block at 1,225,061 independently found by [Riemann](https://github.com/eliottcassidy2000/math/blob/0935cfe4e0ce0834476944f72b2de32603ee1ff3/research/riemann-gilbreath-real-prime-translated-hot-cones.md), whose search went through 10^8. The two apices are 2,2 and the joined apex is 0. At cap 14 the deepest single apex is the width-13 word at 28,023,503. The full counts and witnesses are:

```json
[
  {
    "C": 5,
    "counts": [
      15694346,
      2995395,
      520994,
      188119,
      51446,
      11244,
      2583,
      486,
      107,
      16,
      1,
      2
    ],
    "best": {
      "d": 11,
      "v": 2,
      "start": 1225061,
      "end": 1225127,
      "word": [
        3,
        3,
        3,
        4,
        3,
        2,
        1,
        5,
        1,
        3,
        3,
        2
      ]
    },
    "pair": {
      "d": 11,
      "start": 1225061,
      "end": 1225129,
      "v": [
        2,
        2
      ],
      "word": [
        3,
        3,
        3,
        4,
        3,
        2,
        1,
        5,
        1,
        3,
        3,
        2,
        1
      ]
    },
    "same": {
      "d": 8,
      "v": 2,
      "start": 6340871,
      "prior": 3846197,
      "word": [
        3,
        3,
        4,
        3,
        3,
        5,
        4,
        5,
        1
      ]
    },
    "longest": 28
  },
  {
    "C": 6,
    "counts": [
      20163303,
      5674346,
      1655775,
      507361,
      134233,
      31247,
      7926,
      1378,
      317,
      51,
      12,
      4
    ],
    "best": {
      "d": 11,
      "v": 2,
      "start": 1225061,
      "end": 1225127,
      "word": [
        3,
        3,
        3,
        4,
        3,
        2,
        1,
        5,
        1,
        3,
        3,
        2
      ]
    },
    "pair": {
      "d": 11,
      "start": 1225061,
      "end": 1225129,
      "v": [
        2,
        2
      ],
      "word": [
        3,
        3,
        3,
        4,
        3,
        2,
        1,
        5,
        1,
        3,
        3,
        2,
        1
      ]
    },
    "same": {
      "d": 8,
      "v": 2,
      "start": 6340871,
      "prior": 3846197,
      "word": [
        3,
        3,
        4,
        3,
        3,
        5,
        4,
        5,
        1
      ]
    },
    "longest": 28
  },
  {
    "C": 7,
    "counts": [
      22627868,
      7698473,
      2686942,
      845207,
      255253,
      64732,
      17351,
      3310,
      728,
      150,
      29,
      6,
      1
    ],
    "best": {
      "d": 12,
      "v": 2,
      "start": 28023503,
      "end": 28023587,
      "word": [
        7,
        2,
        4,
        2,
        7,
        2,
        1,
        2,
        3,
        4,
        3,
        2,
        3
      ]
    },
    "pair": {
      "d": 11,
      "start": 1225061,
      "end": 1225129,
      "v": [
        2,
        2
      ],
      "word": [
        3,
        3,
        3,
        4,
        3,
        2,
        1,
        5,
        1,
        3,
        3,
        2,
        1
      ]
    },
    "same": {
      "d": 9,
      "v": 2,
      "start": 13065251,
      "prior": 1936721,
      "word": [
        1,
        5,
        4,
        3,
        2,
        3,
        7,
        3,
        3,
        3
      ]
    },
    "longest": 40
  }
]
```

The sharp admissible terminal widths [24,26,27](https://github.com/eliottcassidy2000/abstract-structures/blob/8adfd61b83dc54e264cd5baee07f0570217391ce/abstract-concepts/gilbreath-two-long-gaps-and-unbounded-separated-gap-cutoffs.md) and [upper bounds through 10^15](https://github.com/eliottcassidy2000/abstract-structures/blob/bf556cd392c985507439d61ec9778f50bdb1a7d7/abstract-concepts/gilbreath-two-gap-terminal-prime-exclusion-through-quadrillion.md) are different: actual realized maximal widths through a billion are just 12,12,13.

## 2. First hit instead of apex

A separate exhaustive scan through 10^8 at cap14 records the *first* depth at which each starting column exceeds one, among cones with at most two long gaps. Its latest first hit is depth8:

- Start 3,058,871; prime offsets 0,2,6,8,12,18,26,32,36,50.
- Half-gap word 1,2,1,2,3,4,3,2,7.
- Left trace 1,1,0,0,0,0,0,0,4.
- Odd interloper offsets and proper divisors: (4,3),(10,3),(14,5),(16,3),(20,11),(22,3),(24,5),(28,3),(30,37),(34,3),(38,7),(40,3),(42,11),(44,5),(46,3),(48,73).

There are four such depth-eight first hits and none later in this scan. The deepest first-hit word appearing at two distinct prime starts is at depth7: starts 10,154,357 and 10,524,947, offsets 0,2,6,12,20,24,26,30,44, left trace 1,1,0,0,1,0,0,2. In particular translation of the *prime values* does preserve a delayed first crossing, whereas shifting one prime index does not preserve a positive-depth first hit (both immediate parents would be binary).

For this repeated word the odd interloper divisors, in order of increasing offset, are:
```
offset   4 8 10 14 16 18 22 28 32 34 36 38 40 42
10524947 3 5  3 23  3  5  3  3 2687 3 7 5 3 17
10154357 3 5  3 491 3  5  3  3 7 3 239 5 3 1609
```
At offset14 the two translated interlopers are coprime; it is impossible to require a common proper divisor for that offset in a single residue class containing both starts. Separate guard classes work, or use a common *shift* of the two actual starts divisible by the product of all their listed guard primes. The latter preserves the whole marked pair of words.

Across shifts of one through 32 prime indices, with the complete union of windows bounded as above, the maximum simultaneous first-hit depth beyond one is 3, with one pair at depth3 and six at depth2. The unique depth3 pair found starts at 77,237, shifted by four gaps; its combined half-gap word is 1,2,3,6,1,2,1,5. Traces to depth3 are 1,1,0,2 and 1,1,0,3. It preserves first-hit depth, not height. This is complementary to [Littlewood's sharp shift-three example](https://github.com/eliottcassidy2000/math/blob/3a68a8c084cf3261be87833d3f1bb5eafa3ef83f/research/littlewood-gilbreath-translated-first-hot-cone-span-42.md).
```json
{
  "best": {
    "d": 8,
    "v": 4,
    "start": 3058871,
    "end": 3058921,
    "word": [
      1,
      2,
      1,
      2,
      3,
      4,
      3,
      2,
      7
    ]
  },
  "same": {
    "d": 7,
    "v": 2,
    "start": 10524947,
    "prior": 10154357,
    "word": [
      1,
      2,
      3,
      4,
      2,
      1,
      2,
      7
    ]
  },
  "pair": {
    "d": 3,
    "delta": 4,
    "start": 77237,
    "end": 77279,
    "word": [
      1,
      2,
      3,
      6,
      1,
      2,
      1,
      5
    ]
  },
  "counts": [
    2804788,
    161973,
    11154,
    3074,
    320,
    75,
    57,
    12,
    4
  ],
  "paircounts": [
    0,
    0,
    6,
    1,
    0,
    0,
    0,
    0,
    0
  ]
}
```

## 3. Conditional sharpness of every admissible finite tape

Let O be an admissible increasing integer offset set, min O=0, max O=D. For each missing integer j between 0 and D choose a distinct prime q_j>D. Require x=-j mod q_j. This kills the interloper but cannot hit a required offset i, since 0<|i-j|<=D. CRT gives one residue x=a mod M (include the parity constraint if desired). The linear forms M t+a+i, i in O, are admissible: at primes dividing M all constant terms are units, and at primes outside M use invertibility of M and the assumed admissibility of O. Thus Dickson's conjecture (in its linear-forms version; see [Granville, Patterns in the primes](https://dms.umontreal.ca/~andrew/PDF/BaltimoreLecture.pdf)) gives infinitely many exact consecutive-prime realizations with all interlopers composite. For simultaneous translates of finitely many actual blocks, take all required offsets in one union and assign each interloper one fixed proper factor from the actual translation; their simultaneous congruences are consistent by construction. Provided the union is admissible, its collection of required linear forms still passes every prime test.

Consequently finite local arithmetically admissible cooling bounds cannot be indefinitely sharpened merely by requiring non-prime interlopers: conditional on Dickson **every** admissible extremal word has actual realizations arbitrarily high. Finite-height exclusion remains powerful and unconditional. To prove unrestricted Gilbreath, one must exploit the anchored prime-2 initial condition or genuine global dependence, not rule out all local hot patterns.

## 4. Exact replay

The streaming identity is A_j(r)=|A_(j-1)(r-1)-A_(j-1)(r)|, A_0(r)=g_r, for each right endpoint r. The maximum permitted suffix begins just after the most recent over-cap gap or the third most recent exceptional gap, whichever is later. Every permitted word ending at r is exactly one A_j(r). Iterating low-to-high uses a saved old A_j as the next previous parent. No probabilistic pruning. In the separate first-hit pass, a ring register per starting gap records whether an earlier positive height had already exceeded 1. All windows fit within 40 gaps in the scans (assert width<64).

```js
function scan(N, caps, firstHit=false) {
  let root=Math.floor(Math.sqrt(N))+1, base=new Uint8Array(root+1), pr=[];
  for(let p=3;p<=root;p+=2) if(!base[p]) {pr.push(p);for(let q=p*p;q<=root;q+=2*p)base[q]=1;}
  const Z=caps.map(C=>({C,left:0,l1:-1,l2:-1,A:new Uint8Array(64),len:0,counts:Array(64).fill(0),first:new Int8Array(128).fill(-1),paircounts:Array(64).fill(0),best:-1,pair:-1,same:-1,delta:Infinity,occ:new Map()}));
  const G=new Uint8Array(128),P=new Uint32Array(128);
  let last=0,r=-1,np=0,B=4000000;
  for(let lo=3;lo<=N;lo+=2*B){
    const n=Math.min(B,Math.floor((N-lo)/2)+1),s=new Uint8Array(n);
    for(const p of pr){if(p*p>lo+2*(n-1))break;let j=Math.max(p*p,Math.ceil(lo/p)*p);if(j%2===0)j+=p;for(let i=(j-lo)/2;i<n;i+=p)s[i]=1;}
    for(let i=0;i<n;i++)if(!s[i]){
      const p=lo+2*i;np++;if(!last){last=p;continue;}
      const g=(p-last)/2;r++;P[r&127]=last;G[r&127]=Math.min(255,g);last=p;
      for(const z of Z){
        z.first[r&127]=-1;
        if(g>z.C){z.left=r+1;z.l1=z.l2=-1;z.len=0;continue;}
        if(g>4){if(z.l2>=z.left)z.left=z.l2+1;z.l2=z.l1;z.l1=r;}
        const w=r-z.left+1;if(w>=64)throw Error('increase registers');
        let v=g;
        for(let d=0;d<w;d++){
          const prev=z.A[d];z.A[d]=v;const st=r-d;
          if(v>1&&(!firstHit||z.first[st&127]<0)){
            z.first[st&127]=d;z.counts[d]++;z.best=Math.max(d,z.best);
            if(!firstHit&&d<z.len&&prev>1&&st-1>=z.left)z.pair=Math.max(d,z.pair);
            if(firstHit&&d>=2)for(let h=1;h<=Math.min(32,st-z.left);h++)if(z.first[(st-h)&127]===d){z.paircounts[d]++;z.pair=Math.max(d,z.pair);}
            if(d>=(firstHit?4:8)&&d>=z.same){const k=Array.from({length:d+1},(_,j)=>G[(st+j)&127]).join(',');if(z.occ.has(k))z.same=Math.max(d,z.same);else z.occ.set(k,P[st&127]);}
          }
          v=Math.abs(prev-v);
        }
        z.len=w;
      }
    }
  }
  return {np,results:Z.map(z=>({C:z.C,best:z.best,pair:z.pair,same:z.same,counts:z.counts.slice(0,z.best+1),paircounts:z.paircounts.slice(0,z.best+1)}))};
}
console.log(scan(1e9,[5,6,7]));
console.log(scan(1e8,[7],true));
```

## 5. Three archive lenses (structural, not asserted equivalences)

- [Distance-Cayley Fourier/Bessel unification, June 6](https://github.com/eliottcassidy2000/math/commit/b90753aff689c5dd1924eaf06eb0f4de9f7c0438): a spectral summary is a floor, and a local rigid gadget supplies information the floor misses. The explicit translated first-hit pair is such a gadget for the boundary-summary problem, but not a bound on chromatic number.
- [Observable Hankel clocks, October 20](https://github.com/eliottcassidy2000/math/commit/951dfeafe94865ebd360e40e97136a863d07bc86): the hidden observation kernel has to be shift-stable. A first-hit flag must be carried in the state, not reconstructed from a later apex. A repeated hot word retains the flag only because the entire word, not merely the parity image, is identical.
- [Bott backbone concentration audit, March 23](https://github.com/eliottcassidy2000/math/commit/869e09776e381f9b20e9105558a556dd0e158a46): a large count of tilings per class need not imply connectedness; likewise many independent admissible hot words need not give realized prime tuples in a fixed height interval. Count the marked target fibers.
