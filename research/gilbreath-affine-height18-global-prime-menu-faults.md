# The full height-18 minimum needs exactly fourteen prime tests

[Euler’s certificate](https://github.com/eliottcassidy2000/math/blob/ba037028729f1749325d987b5b1c9e89b37f1bd2/research/gilbreath-affine-height18-exact-small-prime-certificate.md) fixes the preliminary screen 7,11,13. Remove that restriction. For the [exact winning drift cap](https://github.com/eliottcassidy2000/math/blob/83e4bcd4197e318407038fefe14c54724bdce2ee/research/gilbreath-minimal-smooth-drift-at-height-18.md), every exclusion menu has at least fourteen primes, and every minimum menu contains 7,11,13. This concerns candidate drifts in the already proved smooth exponent model; it is not an existence certificate.

Enumerate both signs of D=6/(2^a3^b5^c), a,b,c≥1, and exact product at most H=2^8 3^93 5^27. There are 908196 signed candidates including the winner and 177883 distinct nonempty failure masks. There are twelve singleton masks, with one witness each:
```
prime  sign,a,b,c
7      +,15,2,6
11     -,1,10,14
13     +,5,49,22
17     -,34,91,17
23     -,4,1,47
29     -,82,37,5
31     -,8,105,15
37     +,29,3,60
41     -,28,37,11
59     -,28,25,23
61     -,46,31,29
79     -,40,25,47
```
These twelve primes are mandatory globally. Among failure masks they do not hit, the three inclusion-minimal ones are {19,53}, {19,71,113}, and {47,83}; witnesses are respectively (-,32,57,15), (-,36,65,31), and (-,94,1,17). All others contain at least one of these masks. Hence the only minimum menus are the twelve mandatory primes plus {19,47} or {19,83}. The smallest possible largest test prime is 79.

## All fault multiplicities and weighted tests

If a test can be repeated on independently read copies, demanding at least k distinguishing probes on every rival has sharp cost 14k. Each mandatory prime takes at least k copies. The last three masks need one separate bank of k for {47,83} and at least k for the first two. Equality in the latter forces every one of its k copies to be 19 because that is the only shared prime. Thus there are exactly k+1 optimal multisets, splitting k copies between 47 and 83 arbitrarily. If repeats are forbidden, k=2 is impossible by any one of the singleton witnesses.

For arbitrary nonnegative additive prices w_p, the minimum cost is
```
k · [ Σ_mandatory w_p + min(w19,w53+min(w71,w113)) + min(w47,w83) ].
```
For each of the k copies needed in both of the first two residual masks, either share a 19 or pay for one individual test from each of the disjoint remainders. The independent third mask is served at its cheaper prime. For a binary comparison against the all-pass winner, k=2t+e+1 suffices and is necessary for fixed banks with t lies and e flagged erasures. Copies must have separately corruptible outputs; this does not cover a shared systematic fault at one prime.

## Exact replay

Build W, valid, U,V,Z and H exactly as in the linked minimum-drift proof. Replace its final exponent loops with the following. There are only 31 nontrivial prime tests; a 31-bit nonnegative mask records every failure.
```js
const F=new Map();let count=0;
for(let a=1;a<U.length;a++)
 for(let b=1;b<V.length&&U[a]*V[b]*5n<=H;b++)
  for(let c=1;c<Z.length&&U[a]*V[b]*Z[c]<=H;c++){
   for(const s of [1,-1]){
    let m=0;
    for(let j=0;j<W.length;j++)if(!valid(a,b,c,s,j,j+1))m|=1<<j;
    if(!F.has(m))F.set(m,[s,a,b,c]);count++;
   }
  }
if(count!==908196||F.size!==177884||
 JSON.stringify(F.get(0))!=='[-1,8,93,27]')throw Error('census');
let M=0;for(const f of F.keys())if(f&&!(f&(f-1)))M|=f;
const ids=m=>W.flatMap(([p],i)=>m&(1<<i)?[p]:[]);
if(String(ids(M))!=='7,11,13,17,23,29,31,37,41,59,61,79')throw Error('forced');
const R=[...F.keys()].filter(f=>f&&!(f&M));
const min=R.filter(f=>!R.some(g=>g!==f&&(g&f)===g));
if(R.length!==5||JSON.stringify(min.map(ids))!=='[[19,53],[19,71,113],[47,83]]')
 throw Error('residual edges');
```
The calculation neither certifies actual consecutive-prime occurrences nor proves the Gilbreath wall.
