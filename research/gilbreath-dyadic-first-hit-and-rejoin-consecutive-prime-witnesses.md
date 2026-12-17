# A dyadic first height-three hit can disappear by the next marked check

These are **interior** windows in the actual consecutive primes, not a failure at the prime-2 wall. Use the half-gaps of an increasing list of odd primes as the source row, and write D for adjacent absolute differences. The height at depth t is the first entry of Dᵗ of that row. Here the mark is the same relative left edge throughout, not a moving minimum.

Two actual consecutive-prime windows have the following source half-gaps and first-column histories, starting at depth one:

| First prime | Nine half-gaps | Depths 1 to 8 |
|---:|---|---|
| 2,109,941 | (4,5,7,3,11,9,1,3,3) | (1,1,1,1,1,1,1,1) |
| 1,063,823 | (4,3,5,1,11,1,9,3,3) | (1,1,1,3,1,1,1,1) |

The entire source parity tape agrees. The **exact** endpoints agree in the depth-four cone (4,11), and in the depth-eight cone (4,3). Nevertheless one window first hits 3 at depth four and has already returned to 1 at depth five. At the later check even the address, source parity, two exact endpoints and actual height all agree. A certificate built from those data cannot infer that there was no earlier first hit.

There is a separate stronger low-residue match on the first cone. Windows beginning at 1,066,987 and 38,839 have first five half-gaps (6,5,7,3,9) and (6,5,3,3,9). The whole depth-four input agrees mod 4 and the exact endpoints agree. Both first three marked heights are 1, but depth four is 1 versus 3. Both are ultimately at 1 again at depth eight. Unlike the first pair, this second pair does not claim matching full nine-site parity. [Euler's height-bit witness](https://github.com/eliottcassidy2000/math/blob/ee7346efeed5213b3f9265648778ef4322234a19/research/gilbreath-dyadic-height-one-bit-prime-wheel-alias.md) gives much higher input congruence at a single apex; the additional restriction here is the prefix of true ones and the checked return. [Littlewood's first odd apex](https://github.com/eliottcassidy2000/math/blob/a88434c218042710b7f436bcf55caaf9a5beb92a/research/littlewood-gilbreath-dyadic-first-odd-apex-signed-bit.md) is a separate alignment, with preceding even heights.

## All-depth exact delayed hit and recovery

Fix n≥2, choose an even H>4, and use a source of half-gaps with x₀=H+1, xₙ=H−4, all others H. Compare with the same source except xₙ=H. The two source rows agree mod 4 everywhere. From depth one onward the modeled benign left column stays 1. In the pulse source, the tail at columns i≥1 lives in {0,4}, so abs-difference divided by 4 is XOR. Its value at depth t≥1 and column i is 4 times binom(t,n−i) mod 2. In particular the left driver's bit at row t is 1 iff n−1 is a submask of t. A zero leaves the left value alone; a four reflects it between 1 and 3.

The first height-three entry occurs at row n. Write d for the least power of two dividing n. Every high run is exactly d rows long, and in particular the first recovery is exactly row n+d. Indeed the low bits of n−1 below bit log₂d are all 1 and that bit itself is 0. Every qualifying block of length 2d in the driver's clock has its two toggles d apart, with their higher bits fixed. At dyadic n the left clock alternates blocks of n ones and n threes from depth one, and returns at the next dyadic depth 2n. The formula concerns any fixed finite window long enough to contain the claimed checks, or the infinite symbolic tape.

There is no ordinary prime-tuple admissibility obstruction to either tape or their union on **any prescribed finite width**. Let s be the total number of marked offsets in both finite templates, counting duplicates if desired; choose H a positive multiple of 2 and of all odd primes ≤s. The actual offsets obtained by summing twice the half-gaps occupy only {0,2,−6} modulo any odd p≤s, because the common step vanishes and the pulse subtracts eight after it. At p=3 only two classes occur, and p≥5 allows all three; at p>s there are fewer marks than residues. At p=2 every offset is even. Thus each finite wheel has a common admissible translation. One may separately guard the skipped even offsets for each template by distinct fresh primes larger than its span; this gives local phases, not a theorem that the longer prescribed consecutive-prime windows occur. At n=2 the simple pulse pattern itself does occur among consecutive primes: (499607,499621,499633,499637,499649,499661), with half-gaps (7,6,2,6,6), yielding heights (1,3,3,1).

Structural transfers: the [binary spike alias](https://github.com/eliottcassidy2000/math/blob/4757dce1eb44884446489bf638bd779bab4864e0/research/gilbreath_full_sign_and_residue_alias_binary_tapes_20261215.md) motivates a fixed amplitude rather than adding arbitrary noise; the [curried Pascal horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) tells which clock bits can first enter; and [seam strategy versus residue](https://github.com/eliottcassidy2000/abstract-structures/blob/0b2a6f44c1c7aa25ec2514765c40caca919ab1f1/abstract-concepts/frieze-wedge-unitary-crt-split-versus-strategy.md) distinguishes a selected first crossing from agreement after gluing. The raw parity and later meeting discard first-hit information even when the relative address is retained.

~~~js
const P=[[2109941,2109949,2109959,2109973,2109979,2110001,2110019,2110021,2110027,2110033],[1063823,1063831,1063837,1063847,1063849,1063871,1063873,1063891,1063897,1063903],[1066987,1066999,1067009,1067023,1067029,1067047,1067057,1067063,1067069,1067083],[38839,38851,38861,38867,38873,38891,38903,38917,38921,38923]];
function prime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;}
const d=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function profile(p){if(p.some(x=>!prime(x)))throw Error("marked composite");
 for(let i=0;i+1<p.length;i++)for(let x=p[i]+1;x<p[i+1];x++)if(prime(x))throw Error("unmarked prime");
 const gaps=p.slice(1).map((x,j)=>(x-p[j])/2), wall=[];
 for(let a=d(gaps);a.length;a=d(a))wall.push(a[0]);return {gaps,wall};
}
const Q=P.map(profile);
const assert=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
assert(Q.map(x=>x.wall),[[1,1,1,1,1,1,1,1],[1,1,1,3,1,1,1,1],[1,1,1,1,1,1,1,1],[1,1,1,3,2,1,1,1]]);
assert(Q[0].gaps.map(x=>x%2),Q[1].gaps.map(x=>x%2));
assert([0,4,8].map(i=>Q[0].gaps[i]),[0,4,8].map(i=>Q[1].gaps[i]));
assert(Q[2].gaps.slice(0,5).map(x=>x%4),Q[3].gaps.slice(0,5).map(x=>x%4));
assert([0,4].map(i=>Q[2].gaps[i]),[0,4].map(i=>Q[3].gaps[i]));
for(let n=2;n<=96;n++){
 const step=n&-n, a=Array.from({length:6*n+1},(_,i)=>i===0?31:i===n?26:30);
 let row=d(a), state=1;
 for(let t=1;t<a.length;t++,row=d(row)){
  assert(row[0],state);
  if(((t&(n-1))===n-1)) state=4-state;
 }
 let row2=a.slice(), pre=[];for(let t=1;t<=n+step;t++){row2=d(row2);if(t>=n-1)pre.push(row2[0]);}
 assert(pre,[1,...Array(step).fill(3),1]);
}
~~~
