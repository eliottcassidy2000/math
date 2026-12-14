# A small final prime gap and a 1.375 log² history can still spoil the wall

The [earlier skipped-history countermodels](https://github.com/eliottcassidy2000/math/blob/0a3af06c3cb8004ca8eb96fc706c660c5e69dc30/research/ramanujan_gilbreath_real_twin_successor_after_skipped_history.md) keep the mod-4 chart and even take a genuine final successor, with earlier gaps bounded by 3 log² of their starting primes. The [prefix cooling cap](https://github.com/eliottcassidy2000/math/blob/9ecfbf926c71e394d24123379b1dbaa8bb2ad132/research/gilbreath_two_step_binary_tail_preservation_gap_cap_20261214.md) is known on finite true prefixes. Here is a sharper negative test of what can replace genuine history:

    2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,83,109,139,167,193,223,251,257.

Every label is prime. The tape keeps the actual consecutive prefix through 47, then agrees with the genuine labels termwise modulo 8. All exact wall heights before the last are 1. The full situated difference chart modulo 4 agrees, including at the last wall. Every gap after the label 5 is at most **(11/8) log² p**, with maximum normalized value **30/log²(109)**, approximately 1.36309. The final transition **251→257 is the immediate prime successor**, with gap just 6. Yet the wall is **5** instead of 1. This is not a Gilbreath counterexample: the intervening history skips primes.

## Exact diagnosis

Freeze the history ending at 251. Its right-edge drivers in raw full-gap units are

    28,2,2,0,2,2,2,0,0,0,2,0,0,0,0,2,0,0,2,0,0,1.

The first driver 28 exceeds the remaining even mass 16 plus 2. After the actual trial gap 6, the first absolute fold gives 22, all remaining even drivers are then subtractive, and the last even height is 6. The old wall is 1, giving |6−1|=5. A smaller *genuine final gap* is not by itself evidence of cooling: in this cone its initial reflection sends it away from the safe range.

Termwise congruence modulo 8 fixes every interior chart cell modulo 4: full interior gaps and their descendants are even, so changing the sign of a difference makes no change modulo 4. The wall congruence is a separate condition. It holds here because the exact wall heights before the last are 1 and the last height is 5. The replay checks the full charts directly as well.

## A finite sharp statement

Fix the exact prefix through 47 and at most 24 total labels. Require termwise mod-8 matching, unit earlier walls, a last height congruent to 1 mod 4 but not equal to 1, and an immediate final successor. Require the gap cap 11/8 log² p after the fixed prefix. **The displayed tape is the only possible witness in that bounded family.** Thus the least multiplier in this family is 30/log²(109); no shorter tape in the family suffices at that multiplier. This is not a minimum over arbitrary prefix lengths, longer tapes, or larger caps. The exhaustive search retains 74 intermediate unit-wall states, by their physical paths rather than merging equal scalar outputs. It reads the actual next prime among all primes, not the next one in a chosen residue class.

```js
const S=new Uint8Array(2000),P=[];for(let i=2;i<S.length;i++)if(!S[i]){
 P.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;
}
const ix=new Map(P.map((p,i)=>[p,i])), tape=P.slice(0,15), C=11/8, hits=[];
const expected=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,83,109,139,167,193,223,251,257];
function step(D,g){const E=[g];for(const a of D)E.push(Math.abs(E.at(-1)-a));return E;}
function logBounds(p){
 let a=1,e=0;while(2*a<=p){a*=2;e++;}
 function f(x){let j=x,z=0;for(let k=0;k<24;k++){z+=2*j/(2*k+1);j*=x*x;}return z;}
 const v=f((p-a)/(p+a))+e*f(1/3);
 return [v-1e-10,v+1e-10];
}
let checks=0;const levels={};
function visit(D){
 const i=tape.length,x=tape.at(-1);
 checks++;levels[i]=(levels[i]??0)+1;if(i===24)return;
 const [lo,hi]=logBounds(x), a=C*lo**2,b=C*hi**2;
 if(Math.floor(a)!==Math.floor(b))throw Error("cap rounding");
 const first=ix.get(x)+1;
 if(x+b>=S.length)throw Error("sieve coverage");
 for(let j=first;j<P.length&&P[j]-x<=a;j++){
  const y=P[j];if(y%8!==P[i]%8)continue;
  const E=step(D,y-x),w=E.at(-1);
  if(w===1){tape.push(y);visit(E);tape.pop();}
  else if(w%4===1&&j===first)hits.push([tape.concat(y),w]);
 }
}
let D=[];for(let j=1;j<tape.length;j++)D=step(D,tape[j]-tape[j-1]);visit(D);
if(checks!==74||hits.length!==1||hits[0][0].join()!==expected.join()||hits[0][1]!==5)throw Error("search");
let A=P.slice(0,24),B=expected.slice();
for(let z=0;A.length;z++){
 if(A.some((v,j)=>(v-B[j])%4))throw Error("chart");
 if(z>0&&(A[0]!==1||B[0]!== (z===23?5:1)))throw Error("wall");
 A=A.slice(1).map((v,j)=>Math.abs(v-A[j]));
 B=B.slice(1).map((v,j)=>Math.abs(v-B[j]));
}
for(let j=2;j<23;j++){
 const d=expected[j+1]-expected[j],[l,h]=logBounds(expected[j]);
 const [x,y]=logBounds(109);
 if(C*l*l<d|| (j!==17&&d/(l*l)>=30/(y*y)))throw Error("peak");
}
```

The atanh-series bound used to bracket the logarithms has argument at most 1/3 and remainder after 24 terms less than 10^−22 per call; the displayed padding also covers numerical rounding in this finite range. None of this supplies a Cramér upper bound for actual consecutive gaps. The use of the earlier immediate-successor condition, not just an eventual small-interval bound plus residue charts, remains an essential missing step in this proof route.
