# An exact ternary suffix guard for binary affine padding

The [one-block 3-adic guard](https://github.com/eliottcassidy2000/each-problem/commit/81374c547e62e2f6357c437558f8b05cd03f1ee8) distinguishes repetition of (3x−1)/2 from no padding. A two-letter version reads the entire trailing word up to its precision budget.

Fix a rail sign s=±1, and two positive halving counts a,b of opposite parity. Let B_e(x)=(3x+s)/2^e, for e=a,b. Evaluate any finite padding word on a fixed 3-adic seed x≡0 mod3; newest letters are on the outside of the composition. The empty word is allowed. For two distinct finite words w,w', let j be the length of their longest common suffix in chronological order. Then

    v₃(B_w(x)−B_w'(x)) = j.

The same holds if the two seeds differ but are both 0 mod3. Indeed each removed common outer letter multiplies the difference by 3 times a unit. At the first unequal outer letters the outputs are distinct mod3, because 2^a and 2^b have opposite residues. If instead one word ends, one side reads the seed residue 0, while the other reads a unit. Postcompose through any affine R with slope 3^k times a 3-adic unit and add k to this exact distance.

## Guard and decoding

Modulo 3^(k+h), after removing R's known translation and unit part, the record identifies the last h letters or the complete word if it has fewer than h letters. The outer digit is 0 at the end of the word and the two unit digits name a or b. At a nonzero digit, replace y by (2^e y−s)/3, losing exactly one digit, and repeat. There are exactly 2^(h+1)−1 distinct observations from all finite word lengths, consisting of 2^h depth-h cylinders and 2^h−1 shorter terminal classes. The depth h cannot be achieved with any lower power of three: two words with a common suffix of length h−1 and different next letters are still indistinguishable. Mod 3^k and shallower the affine postcomposition alone collapses the labels. If the seed is not marked 0 mod3, the distance law still applies at unequal letters, but the proof no longer rules out confusion between a terminal seed and a continued word.

On exactly h letters the residue support is 2^h classes among 3^h; the nested infinite-suffix cylinder set has Haar mass zero, and uniform fair letters push to the uniform measure on each such 2^h-cylinder level. These are statements about the marked affine family, not prime density or positive-orbit convergence.

## Integer realizability, and its limit

For any finite requested exponent word, positive odd starting integers realizing it on its chosen sign rail form a single class modulo 2^(1+sum(e)). Inductively, a fixed prefix ending with an odd state lets that state vary by odd multiples of 2 as the starting class is varied modulo its period. The next condition 3y+s ≡ 2^e mod 2^(e+1) selects a unique lift of the odd state class. CRT therefore permits each individual word to realize any assigned seed residue mod 3^D. These can be different positive starting integers; no one orbit realizes all the word addresses. For the following affine R we only assert the residue guard, not that R is the admissible continuation after each padding.

Replay: 97,992 exact address/decoder checks, both signs, four parity-opposed exponent pairs, three marked seeds and h≤10.

```js
(() => {
let checks=0;
const p3=(k)=>3n**BigInt(k);
const mod=(a,m)=>((a%m)+m)%m;
for(const [a,b] of [[1,2],[2,3],[3,6],[4,7]])for(const s of [-1n,1n])
for(let h=0;h<=10;h++){
 const m=p3(h),inv2=(m+1n)/2n, maps=[a,b].map(e=>x=>mod((3n*x+s)*inv2**BigInt(e),m));
 for(const x of [0n,6n,9n]){let all=[[mod(x,m),'']],level=all;
 for(let j=1;j<=h;j++){level=level.flatMap(([y,w])=>maps.map((B,j)=>[B(y),j+w]));all=all.concat(level);}
 const exp=2**(h+1)-1;
 if(new Set(all.map(([y])=>y)).size!==exp)throw Error("count");
 for(const [y,w] of all){
 let z=y, d=h, got=''; while(d>0&&z%3n!==0n){const t=maps.findIndex(B=>B(0n)%3n===z%3n);
 got+=t; const m2=p3(d); z=mod(2n**BigInt([a,b][t])*z-s,m2)/3n;d--; }
 if(got!==w)throw Error("word"); if(d>0&&z!==mod(x,p3(d)))throw Error("sentinel");
 checks++;
 }
 }
}
return checks;
})()
```
