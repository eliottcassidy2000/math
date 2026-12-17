# Rebuilding a 34-gap word around one marked gap of 18

The [direct edits of the cap-16 catalogue](https://github.com/eliottcassidy2000/math/blob/6e2284bfbf14cbd5f94c8471a7451cb9932f9493/research/gilbreath-cap16-34-catalogue-single-gap18-wall-cooling.md) cool through 119 at best. Instead of editing a complete word, rebuild both arms with a shared wheel phase. Keep the same 1-or-7 adjacent half-gap difference on each arm and allow both contacts of the single exceptional half-gap 9 to be unrestricted. The absolute-difference triangle is applied to the *whole* word, not independently to the two arms.

There are 41,566 distinct words surviving the 13# wheel, of which 13,022 are fully admissible (35 prime sites). Counts by normalized interior apex 0 through 5 are 11,880, 36, 886, 18, 168, 34. None reach height six in this language. The language is a chosen extension of the cap-16 cycle vocabulary, not a proof every mixed-cap height-six word lies in it.

The best initial odd wall cooling interval is through **337**, from the unique oriented word
```
1876543212345454323456765697878787
```
The mark is at position 27, the control mass is 336, and the apex is zero. The first failure is 339. If apex five is required, the unique best oriented word is
```
1987654321818123432345678765432345
```
The mark is at position 2, control mass 306, first failure 269, and cooling is through **267**. These are wheel-admissible witnesses, not located runs of consecutive primes.

## Replay

The state is (x,g,b) with x the running sum of half-gaps modulo 15015, g the last half-gap, and b the used-exception bit. For each p in 3,5,7,11,13 set the forbidden residue to (p−1)/2, i.e. the start phase of the normalized ordinary form 1+2x. Iterate all legal initial states. Memoize the maximum continuation length; with no new 9 the finite ordinary directed graph is acyclic (also directly checked by a recursion-stack guard). A 9 arc always moves from b=0 to b=1 and cannot introduce a directed cycle. Thus only branches reaching length 34 need enumeration. Deduplicate the words; then check for a covered residue modulo 17,19,23,29,31. Primes ≥37 cannot be covered, and 2 cannot be covered by even offsets.

```js
const W=15015,U=new Uint8Array(W).fill(1);
for(const p of [3,5,7,11,13])for(let j=(p-1)/2;j<W;j+=p)U[j]=0;
const M=new Int16Array(20*W).fill(-1),N=34,S=new Set();
function step(x,g,b,emit){
 for(let h=1;h<=9;h++){
  const y=(x+h)%W;
  if(!U[y]||(h===9&&b)||(h!==9&&g!==9&&![1,7].includes(Math.abs(h-g))))continue;
  emit(y,h,b||+(h===9));
 }
}
function f(x,g,b){
 const z=(2*x+b)*10+g;
 if(M[z]===-2)throw Error("cycle");
 if(M[z]>=0)return M[z];
 M[z]=-2;
 let n=0;step(x,g,b,(y,h,a)=>n=Math.max(n,1+f(y,h,a)));return M[z]=n;
}
function go(x,g,b,w){
 if(w.length===N){if(b)S.add(w.join(""));return;}
 step(x,g,b,(y,h,a)=>{if(w.length+1+f(y,h,a)>=N){w.push(h);go(y,h,a,w);w.pop();}});
}
for(let x=0;x<W;x++)if(U[x])for(let g=1;g<=9;g++)if(U[(x+g)%W]){
 const b=+(g===9),y=(x+g)%W;if(1+f(y,g,b)>=N)go(y,g,b,[g]);
}
const hist=new Uint32Array(10),best=[];
for(const str of S){
 let a=Array.from(str,Number);const A=[0],C=[];
 for(const x of a)A.push(A.at(-1)+x);
 if([17,19,23,29,31].some(p=>new Set(A.map(x=>x%p)).size===p))continue;
 while(a.length){C.push(2*a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 const q=C.at(-1)/2;hist[q]++;let h=1;
 while(C.reduce((v,c)=>Math.abs(v-c),h)===1)h+=2;
 if(!best[q]||h>best[q].h)best[q]={h,words:[str]};
 else if(h===best[q].h)best[q].words.push(str);
}
console.log(S.size,Array.from(hist),best);
```

The useful distinction is between replacing a letter in an optimized unmarked patch and freely selecting two new arms with one distinguished join. The latter recovers the old control vocabulary on either side while permitting a different joint wheel phase.
