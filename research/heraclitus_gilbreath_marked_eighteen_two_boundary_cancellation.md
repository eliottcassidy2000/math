# Two-sided wall cancellation around one marked gap of 18

[The rebuilt-arm catalogue](https://github.com/eliottcassidy2000/math/blob/0f974bef3f8ae49b547c6cbecd21a94c9038df87/research/gilbreath-cap16-single-gap18-rebuild-both-arms.md) finds the best *one-ended* cooling to 1 in a 34-gap language with one gap of 18. This keeps the same 13,022 fully admissible words and tests both ends of the same packet independently. Two ends can cancel without either cooling to 1.

## Exact separation of the two boundary maps

Let a be the interior row of n ordinary even gaps. Set c_i to the leftmost entry of D^i a and d_i to the rightmost one. Put a positive odd value h on the left and another g on the right. At each step the interior row is still even; the two ends undergo their own updates against c_i and d_i. After n steps only the two odd values F_L(h) and F_R(g) remain. The final value is their absolute difference. The right map is precisely the left map on the reversed gap word. This is an exact join only for the same packet with both exterior boundary values supplied.

For an odd-end map F, write H(F) for the largest odd cutoff such that F stays constant and equal to F(1) on every odd input from 1 through that cutoff. This is finite because F(h)=h−S for h>S, where S is the sum of controls. Consequently, a packet cancels for **every independently chosen** h,g from 1 through an odd bound H exactly when
```
F_L(1)=F_R(1)  and  H≤min(H(F_L), H(F_R)).
```
Necessity follows by holding one boundary at 1 while varying the other. Requiring both outputs to be 1 is sufficient but can be unnecessarily strong.

## Full two-boundary census

Oriented words are counted separately from their reflections. Apex is the normalized interior half-gap apex of the existing catalogue. A dash means it is impossible even for the pair (1,1).

| Apex | Words | Cancel at (1,1) | Largest common bound if both outputs must be 1 | Largest common bound for exact cancellation |
|---:|---:|---:|---:|---:|
| 0 | 11880 | 9580 | 215 | 215 |
| 1 | 36 | 14 | 19 | 19 |
| 2 | 886 | 400 | 81 | 193 |
| 3 | 18 | 4 | — | 5 |
| 4 | 168 | 60 | 1 | 7 |
| 5 | 34 | 4 | — | 1 |

For apex two the word `1876543212345454398781234567878787` has both endpoints equal to **3** throughout cutoffs 237 and 193. It and its reflection are the only optimal orientations in that row. For apex five, the one-sided height-267 record has terminal states 1 and 3 at unit inputs, so it fails before either end is varied. Four other orientations do cancel at (1,1) with common output 3 or 9, and none cancels on the full two-input square through 3.

This is a finite admissible-tape result with two virtual odd boundaries. Consecutive odd primes ordinarily have only even gaps. No such tape is claimed to occur on actual primes or to lie on the true leading wall at prime 2.

## Complete replay

The first part is the cited shared-phase enumeration, retained to make this audit standalone. The extra analysis computes both constant prefixes instead of maximizing only the left prefix with target 1.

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

function ctl(w){let a=Array.from(w,Number),C=[];while(a.length){C.push(2*a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return C;}
function head(C){const r=C.reduce((v,c)=>Math.abs(v-c),1);for(let h=3;;h+=2)if(C.reduce((v,c)=>Math.abs(v-c),h)!==r)return [r,h-2];}
const rows=Array.from({length:6},()=>({total:0,equal:0,best1:-1,best:-1,words:[]}));
for(const str of S){
 const off=[0];for(const x of str)off.push(off.at(-1)+Number(x));
 if([17,19,23,29,31].some(p=>new Set(off.map(x=>x%p)).size===p))continue;
 const C=ctl(str),q=C.at(-1)/2,[a,L]=head(C),[b,R]=head(ctl([...str].reverse().join("")));
 const z=rows[q];z.total++;if(a!==b)continue;z.equal++;
 const t=Math.min(L,R);if(a===1)z.best1=Math.max(z.best1,t);
 if(t>z.best){z.best=t;z.words=[];}if(t===z.best)z.words.push([str,a,L,R]);
}
const table=rows.map(z=>[z.total,z.equal,z.best1,z.best,z.words.length]);
if(JSON.stringify(table)!==JSON.stringify([[11880,9580,215,215,2],[36,14,19,19,2],[886,400,81,193,2],[18,4,-1,5,2],[168,60,1,7,2],[34,4,-1,1,4]]))throw Error("census");
if(!rows[2].words.some(([w,a,L,R])=>w==="1876543212345454398781234567878787"&&a===3&&L===237&&R===193))throw Error("height-two witness");

```
