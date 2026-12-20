# Three ones are exact on the live Gilbreath band through wheel 191

[The synchronized Pascal compiler](https://github.com/eliottcassidy2000/math/blob/88f3323e826318b1b4f802a9d74e25434fe0e853/research/gilbreath-live-band-first-wheel-threshold-synchronous-pascal.md) rules out all patterns of weight at most two at wheel 179 on the fixed 57-site band after 108 cap-16 appends from 99,991. I found a history with precisely three ones (zero-based sites **2, 11, 40**) which lifts through wheel **191**. Thus 179, 181 and 191 all have exact minimum three, well below the 14 ones that would pay the full entering debt. The history has a unique eligible endpoint at 101,221 through 191 and loses its lift on adding 193. This last observation rules out that history only, not all three-site patterns.

Chronological parity history:
```
000100010101101101101011010001101001101101110011100010111100011001100111011011110111101011010101110010100010
```

Replay using the diagonal and primes functions in the linked source. It independently evaluates both the Pascal band and the wheel path (not a reused syndrome check).
```js
const H="000100010101101101101011010001101001101101110011100010111100011001100111011011110111101011010101110010100010".split("").map(Number);
const [p,A]=diagonal(100000),V=Uint8Array.from(A,a=>a&1);
if(p!==99991||H.length!==108)throw Error("seed");
for(let t=0;t<108;t++){let z=0;for(let i=0;i<V.length;i++){const x=V[i];V[i]=z;z^=x;}}
const I=[];
for(let i=9533;i<9590;i++){
 let bit=V[i],r=i&127;
 for(let j=0;j<108;j++)if((j&r)===j)bit^=H[107-j];
 if(bit)I.push(i-9533);
}
if(I.join()!=="2,11,40")throw Error("band");
function ends(w){
 const P=primes(w).slice(1);let S=new Set([99991]);
 for(const b of H){const N=new Set();for(const x of S)for(let d=b?1:2;d<=16;d+=2){
   const y=x+2*d;if(P.every(q=>y%q))N.add(y);
 }S=N;}return [...S];
}
if(ends(191).join()!=="101221"||ends(193).length)throw Error("wheel");
```

Monotonicity in the wheel gives the lower and upper bounds on the entire stated interval from the two endpoint checks. The result separates actual mark positions, the number of ones at the fold, and the chosen parity history; those are not interchangeable. No eligible path is represented as actual consecutive primes.

## Wheel 197 forces at least four ones

In a separate run, the linked synchronous compiler rejected all 29,260 patterns of weight three at wheel 197. Lower weights already fail at 179, so the minimum at 197 is at least four, without a claim of exactness. The gap-cap path itself remains feasible there. To reproduce, use the compiler's syndromeData, solve, and flip functions:
```js
const D=syndromeData();let n=0;
for(let i=0;i<57;i++){
 const a=flip(D,i);
 for(let j=i+1;j<57;j++){
  const b=flip(a,j);
  for(let k=j+1;k<57;k++){
   n++;
   if(solve(197,flip(b,k)).path)throw Error([i,j,k]);
  }
 }
}
if(n!==29260)throw Error(n);
```
This run did not finish the separate exhaustive test at 193, and neither result reaches the required 14 ones.
