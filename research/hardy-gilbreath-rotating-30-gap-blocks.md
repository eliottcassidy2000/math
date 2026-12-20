# A mixed-rotation prime-gap cap at span 30

[Euclid's literal-repeat wheel](https://github.com/eliottcassidy2000/math/blob/df59a6d2442d770785dd8433c52c7cfec0dfe33f/research/euclid-gilbreath-literal-repeat-wheel-runs.md) proves that (2,10,2,10,6) cannot repeat three times. What if each aligned block is allowed to choose a different cyclic rotation? This retains the *actual* gap values, but no longer fixes where inside the block a particular gap occurs.

**Result.** At most three blocks can be aligned, even for prime tuples that need not be consecutive, when the first prime is above 11. Exactly five ordered triples of rotations are admissible as prime tuples. No triple occurs at any positive prime start up through 10^10, even without imposing consecutiveness. Among consecutive primes up through 2,000,000 there are three starts with two blocks: 4201 with rotations (3,1), 4211 with (4,2), and Euclid's 4229 with (0,0). Indices are zero-based left shifts. This neither rules out larger actual triples nor bounds unrestricted gaps.

## Keep a named mask at each aligned position

A rotation is represented by its six ordered prefix offsets A_i, including 0 and 30. At aligned block j and phase a modulo p, rotation i is legal exactly when none of a+30j+A_i vanishes. Intersect the five-bit masks across primes **before** choosing a rotation. Marginal nonempty masks at each prime would allow different rotations at the same position and give a false positive.

The primes 2,3,5 leave seven start phases modulo 30. For a run of four, adding 7 leaves only phase 179 modulo 210, with masks [4,5,1,1] (bit i is rotation i). Its eleven lifts modulo 2310 all die modulo 11. This unconditional four-block exclusion uses primer-count residues only and remains valid for arbitrarily large start. For three blocks, test each of the 125 rotation triples: exactly (2,0,0), (2,2,0), (3,1,1), (3,3,1), and (4,4,2) pass all primes through 13. No prime above 16 can cover all residues because there are exactly 16 required offsets. Thus this admissibility list is exact, not a prime existence assertion.

## Bounded exact replay

For each admissible triple phase, enumerate nonnegative representatives up to 10^10 in the CRT wheel through 31. The total modulus 200560490130 exceeds the height limit, so the survivors are exactly the listed starts (filter out ≤31, which are checked directly). Trial divide every necessary prime up to the square root. Counts entering the primality step by triple are 4885, 819, 1614, 1633, and 1327, and every start fails at some required offset. The same exact modular restriction strengthens a block-mismatch bound: against the class of rotated words, any run of B disjoint aligned five-gap blocks above 11 must contain at least floor(B/4) mismatches. For starts within 10^10, floor(B/3) applies as long as all candidate triple subruns start within the checked height. There is no implication for parity-only blocks.

```js
const W=[2,10,2,10,6], A=W.map((_,r)=>W.slice(r).concat(W.slice(0,r)))
 .map(v=>v.reduce((a,x)=>(a.push(a.at(-1)+x),a),[0]));
const P=[2,3,5,7,11,13,17,19,23,29,31], H=10**10;
function off(keys){return [...new Set(keys.flatMap((r,j)=>A[r].map(x=>30*j+x)))];}
function good(X,p){return new Set(X.map(x=>x%p)).size<p;}
const V=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++){
 const K=[a,b,c],X=off(K);if(P.slice(0,6).every(p=>good(X,p)))V.push([K,X]);
 for(let e=0;e<5;e++)if(P.slice(0,5).every(p=>good(off([a,b,c,e]),p)))throw Error("four");
}
const B=Math.ceil(Math.sqrt(H+90)), mark=new Uint8Array(B+1),pr=[];
for(let p=2;p<=B;p++)if(!mark[p]){pr.push(p);for(let j=p*p;j<=B;j+=p)mark[j]=1;}
function prime(n){if(n<2)return false;for(let p of pr){if(p*p>n)return true;if(n%p===0)return false;}return true;}
const C=[];
for(let [K,X] of V){
 let S=[0], M=1;
 for(let p of P){
  let banned=new Set(X.map(x=>(p-x%p)%p)),next=[];
  for(let a of S)for(let k=0;k<p;k++){let z=a+M*k;if(z<=H&&!banned.has(z%p))next.push(z);}
  S=next;M*=p;
 }
 S=S.filter(a=>a>31);C.push(S.length);
 if(S.some(a=>X.every(x=>prime(a+x))))throw Error(K);
}
if(JSON.stringify(C)!=="[4885,819,1614,1633,1327]")throw Error(C);
// Small starts are exceptions to elimination by p. Test all rotation triples there.
for(let s=2;s<=31;s++)for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)
 if(off([a,b,c]).every(x=>prime(s+x)))throw Error("small");
```
