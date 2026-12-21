# Full-history primality guards for the span-39 missing corner

2026-12-21 Shannon. Extends [our span-39 missing-corner tensor](https://github.com/eliottcassidy2000/math/blob/55f78be9be6427bf42cee7535af412f87792f1ce/research/shannon-gilbreath-wheel1155-span39-missing-corner-tensor.md) and [Fermat's two-diamond composite guards](https://github.com/eliottcassidy2000/math/blob/2ff0db607576f8939d82d6cec81b48cb9e82a0c0/research/fermat-gilbreath-span18-paired-adjacency-guards.md).

At the compulsory 112–151 half-span window, the named start state (751,4,1,1,0) has a unique wheel-legal cap-five history of four half-gaps: 4354, starting at residue 719. Include this history in every branch. The complete blocks have 16 selected sites and eight additional wheel survivors over physical span 110. For the accepted three branches and the missing corner respectively, the minimum extra prime counts are 5,5,6,5; among these minima the smallest maximum guard primes are 31,31,37,29. Thus the missing corner is actually cheaper in largest required prime than *every* accepted branch; primality sieving cannot dismiss it merely on local guard cost. Every selected tuple is admissible, including mod 13 (exactly ten occupied classes). This also incorporates the old marked state, rather than supposing it independently.

```json
[
 [
  "35154335424",
  110,
  [
   0,
   8,
   14,
   24,
   32,
   38,
   48,
   50,
   60,
   68,
   74,
   80,
   90,
   98,
   102,
   110
  ],
  [
   12,
   20,
   42,
   54,
   78,
   92,
   104,
   108
  ],
  [
   [
    13,
    9
   ],
   [
    19,
    3
   ],
   [
    23,
    11
   ],
   [
    29,
    9
   ],
   [
    31,
    20
   ]
  ],
  10
 ],
 [
  "35334515424",
  110,
  [
   0,
   8,
   14,
   24,
   32,
   38,
   48,
   54,
   60,
   68,
   78,
   80,
   90,
   98,
   102,
   110
  ],
  [
   12,
   20,
   42,
   50,
   74,
   92,
   104,
   108
  ],
  [
   [
    17,
    11
   ],
   [
    19,
    7
   ],
   [
    23,
    3
   ],
   [
    29,
    24
   ],
   [
    31,
    20
   ]
  ],
  10
 ],
 [
  "53334515424",
  110,
  [
   0,
   8,
   14,
   24,
   32,
   42,
   48,
   54,
   60,
   68,
   78,
   80,
   90,
   98,
   102,
   110
  ],
  [
   12,
   20,
   38,
   50,
   74,
   92,
   104,
   108
  ],
  [
   [
    17,
    11
   ],
   [
    19,
    7
   ],
   [
    23,
    3
   ],
   [
    29,
    20
   ],
   [
    31,
    1
   ],
   [
    37,
    7
   ]
  ],
  10
 ],
 [
  "53154335424",
  110,
  [
   0,
   8,
   14,
   24,
   32,
   42,
   48,
   50,
   60,
   68,
   74,
   80,
   90,
   98,
   102,
   110
  ],
  [
   12,
   20,
   38,
   54,
   78,
   92,
   104,
   108
  ],
  [
   [
    13,
    9
   ],
   [
    17,
    13
   ],
   [
    19,
    3
   ],
   [
    23,
    11
   ],
   [
    29,
    9
   ]
  ],
  10
 ]
]
```

In each record the fields are branch word, physical span, selected offsets, unselected wheel survivors, prime/residue guard pairs, number of selected residue classes mod 13. The root is odd and congruent to 719 mod 1155. For each guard [p,r] impose root congruent r mod p, independently by CRT. All omitted odd integers in the whole block are divisible by existing or added guards; the chosen offsets are coprime to all guards. At every other prime q≥17 the 16 selected offsets cannot cover all residues; mod 13 the census shows ten classes, and all smaller primes are in the wheel. Dickson's conjecture would therefore make every such block, including the missing corner, appear infinitely often as a sequence of consecutive primes. This is conditional and does not establish Dickson, Gilbreath, or any particular genuine prime occurrence.

## Exact minimum guard search

Each new prime contributes at most one nonempty mask of omitted offsets sharing a class and not meeting any selected class. DP over union masks, one prime at a time, minimizing the number of primes: this is exhaustive by CRT. Beyond span 110 the masks are singletons; the first eight primes above 110 suffice to replace any larger primes in a minimum certificate. Enumerating through 259 therefore certainly suffices. Replay using the four records above:
```js
for(const [w,N,yes,no,want,c] of A){
 let D=Array(1<<no.length);D[0]=[];
 for(let p=13;p<=259;p++){
  if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
  let M=new Map();
  for(let x of no)if(yes.every(y=>(x-y)%p)){
   let m=no.reduce((m,y,i)=>m|((x-y)%p?0:1<<i),0);
   M.set(m,(p-x%p)%p);
  }
  let E=D.slice();
  for(let i=0;i<D.length;i++)if(D[i])for(let [m,r]of M)
   if(!E[i|m]||D[i].length+1<E[i|m].length)E[i|m]=[...D[i],[p,r]];
  D=E;
 }
 let z=D.at(-1);
 if(z.length!==want.length||z.at(-1)[0]!==want.at(-1)[0])throw Error(w);
}
```

## Extended primitive cutoff

Independently extend Euler's recursion to span 50: no second jump after 39. There are 341 primitive instances through 50; at spans 41..50 the counts are 0,0,0,0,8,0,8,0,0,10. All cutoffs 39–50 give 339738624 and precisely lengths 173–200. This is the fixed-frame primitive packing optimum, not the unrestricted observation fiber.

The main distinction is now threefold: composite guards constrain adjacency, a named history constrains the start state, and the interior fourth-row output constrains the missing corner. Even exact certificates for the first two do not imply the third.
