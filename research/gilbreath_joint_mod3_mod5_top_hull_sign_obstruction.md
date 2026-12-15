# The first jointly forbidden mod-3 and mod-5 words in a top Gilbreath hull

[Euclid's exact mod-three language](https://github.com/eliottcassidy2000/each-problem/blob/ff56eebbed629b4f06f90e2fc9c301dd8f1867e4/gilbreath/prime-wheel-binary-top-height-hull-word-language.md) · [Top-height full-hull law](https://github.com/eliottcassidy2000/math/blob/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7/research/gilbreath_top_height_binary_hull_exact_cooling_law.md).

Let positive half-gaps a_i generate odd labels by p_(i+1)=p_i+2a_i. Suppose a finite first-difference block has |a_(i+1)−a_i|∈{0,H}, with gcd(H,15)=1. Its marks record H rather than zero. For each mark 1, there is a **single actual sign** of a_(i+1)−a_i, not one sign per prime of the wheel. That sign cannot be forgotten before testing residues.

**Theorem.** The first two binary words realized separately with labels avoiding 0 mod 3 and with labels avoiding 0 mod 5, but not simultaneously, are the length-eight reversals **00011100** and **00111000**. This forbids either word anywhere inside an actual consecutive-prime first-difference hull of this form after prime 5. The wheel model is exact as a finite-state language and does not require a conjecture about primes.

## Direct obstruction

Divide labels by 2H and half-gaps by H modulo the prime being tested; a gap update is now ±1 or zero. In 00011100, a run of at least two zeros forces a constant half-gap to be zero mod 3, because otherwise three equally spaced labels hit zero. Thus the triples of nonzero changes connect half-gaps 0 to 0 mod 3. Their three signs must all agree. The all-plus signs are feasible mod 3: start at label residue 1, gap residue zero, so the cumulative increments are zero or one. Negation gives the other orientation.

Mod 5, the leading three zeros force the *first* half-gap to be zero: four equal gaps give five labels. With all-plus signs the cumulative increments, before the initial offset, run through 0,1,3,6,9,12 (plus repetitions of 0), covering all residues mod 5. All-minus is the negation and is equally impossible. But plus, plus, minus is feasible mod 5: its increments visit only 0,1,3,4 modulo 5; start at label residue 3 to avoid zero. Thus the local signs are incompatible although both projected mark tests pass. Reversal preserves the language: reverse the order of gaps, and reverse and negate the increasing labels before translating by a permitted additive multiple.

## Exact transfer and short-length census

For odd modulus M coprime to H, a state (u,v) stores the scaled label at a gap's left endpoint and the scaled gap. Both u and u+v must be units mod M. On a zero mark the next state is (u+v,v); on a one it is (u+v,v+1) or (u+v,v−1). A path certifies the exact wheel: choose representatives for the initial label and gap, enforce parity by CRT, and make the initial half-gap sufficiently large in its residue class to keep all integer gaps positive. Use the path's common signs in the integer recurrence. A real tape necessarily produces such a path. For M=15 there are 64 initial possible states, one per ordered pair of unit endpoints.

Determinize by sets of states. Exhaustion of binary words through length eight finds no separate-versus-joint failure below eight, and precisely the two words above at eight. At lengths 8, 12, 16, 20, 24, the synchronized mod-15 automaton accepts respectively 112, 981, 7,972, 62,625, 481,295 words, including the all-zero word. For comparison the mod-three language alone accepts 114, 1,081, 10,252, 97,229, 922,111. The base automaton yields 1,590 reachable subsets including the empty reject state, and 1,091 classes after exact binary DFA minimization.

On 262,142 consecutive half-gaps from primes 7 through 3,681,151, the numbers of nonzero binary first-difference hull words with gcd(H,15)=1 at lengths 8, 9, 10, 12 were 19, 6, 3, 0 (overlapping occurrences allowed, maximum H=2 in those hits). For instance 347–397 gives 11110111 at H=1. These are sample counts, not a statement about the infinite tape. The fixed-wheel bumped-gap obstruction from Euclid still applies: enforcing joint signs does not make uniform cooling true or give the prime-2 wall.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function accepts(M,w){
 let S=[];
 for(let u=0;u<M;u++)for(let v=0;v<M;v++)
   if(gcd(u,M)===1&&gcd((u+v)%M,M)===1)S.push([u,v]);
 for(const bit of w){
   const T=new Map();
   for(const [u,v] of S)for(const s of bit==="0"?[0]:[-1,1]){
     const U=(u+v)%M,V=(v+s+M)%M;
     if(gcd((U+V)%M,M)===1)T.set(M*U+V,[U,V]);
   }
   S=[...T.values()];
 }
 return S.length>0;
}
for(let n=1;n<=8;n++){
 const bad=[];
 for(let i=0;i<2**n;i++){
  const w=i.toString(2).padStart(n,"0");
  if(accepts(3,w)&&accepts(5,w)&&!accepts(15,w))bad.push(w);
 }
 console.log(n,bad);
}
```
