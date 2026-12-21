# A non-dyadic wheel reserve cools in 16 rows at wheel 165

[Parmenides's periodic zero reserves](https://github.com/eliottcassidy2000/abstract-structures/blob/a4e477333e10659d52e4cef30d39dd179fb5e0b2/concepts/marked-path-jet-comparison/gilbreath-wheel-cap-dyadic-zero-reserves.md) use power-of-two periods at the sharp wheel cap. Dropping the requirement on the **gap period** can improve both period and cooling time, and the two types of period can be separated exactly.

For W=165, the sharp physical gap cap is 20 (index cap J=5 on points x=4i+W). The shortest periodically repeating gap word which stays on the wheel and ever reaches an integer all-zero row has period **48**, not the smallest dyadic period **64**. For the shortest period an anchored census gives 544 parity-eligible words and **228 exact cooling words**. Every one of those 228 first becomes zero at row **16**. A dyadic 64-step one-lap reserve cannot cool before row 64 because its total index increment is odd.

One optimal word, starting at reduced index **8**, is:
```
5,1,5,4,5,4,5,4,5,3,4,5,4,5,4,2,1,5,3,4,3,2,3,4,3,3,2,3,4,5,4,2,3,1,5,4,5,4,3,2,1,5,4,3,2,1,2,4
```
It winds once, by 165 index units. At W=105, no non-dyadic shortening is possible: period 32 remains optimal even among all periods, not just dyadic ones.

## Exact length criterion for dyadic constructions

Take W squarefree (otherwise use its radical). A periodically repeating word on reduced indices has total index increment a multiple of W. Indeed if some wheel prime p did not divide the increment, repeated traversals of the starting point would cycle through the forbidden zero modulo p. At cap J, *every* crossing of a largest reduced-residue gap must use its two endpoints. Fix one such gap and cut the cycle just before it. A one-lap word can have any length from its greedy minimum L to phi(W): choose the farthest allowed next index at each step until the end of the lap, and insert any discarded allowed indices individually to get intermediate lengths. Greedy is optimal because after the same number of steps its index is at least that of any competitor: a competitor's next index either lies behind the current greedy index or is reachable from it within J. This also proves shortest W=105 lap length 25 and shortest W=165 lap length 40.

Every multiple-lap word splits at the fixed mandatory gap, so the complete length set is the union of intervals [hL,h phi(W)] for integers h >= 1. The minimum dyadic period is therefore the first power of two P with ceil(P/phi(W)) <= floor(P/L). In the two examples it gives 32 and 64.

## Parity obstruction and exhaustive census below the dyadic period

For a candidate period N put d=2^v2(N), and let T be cyclic shift on parity words. If an integer trajectory reaches zero, its parity is killed by some power of 1+T. It is independently killed by T^N-1. Over F2 their greatest common divisor, for a sufficiently large power of 1+T, is (1+T)^d=1+T^d: N/d is odd. Thus the initial parity must already have period dividing d. Conversely this criterion exactly detects *eventual parity zero*, not integer zero.

For one winding the sum of index gaps is odd. Since N/d is odd, the d-slot parity block has odd sum. Then the first zero parity row is exactly d: in a d-cycle the (d-1)-st difference parity is the sum of all slots, since every coefficient in Pascal row d-1 is odd. This explains why the 48-step word can cool at 16, and why it cannot cool sooner.

At W=105 and W=165 multiple windings cannot give a shorter word: two laps need at least ceil(2W/5) steps, already beyond 32 and 48 respectively. For the finite check below, begin on the first largest gap (47 to 52 at W=105; 8 to 13 at W=165) and enumerate all one-lap paths for every prospective shorter period. After imposing the d-slot parity restriction the W=105 search has no candidates below 32, and the W=165 search has none below 48. The integer check at 48 stops at zero or when a complete cyclic row recurs, so its 228/544 count is exact. Counts are rooted at the indicated largest-gap crossing, not sums over rotations.

## Replay

```js
function audit(W,maxN){
 const gcd=(a,b)=>b?gcd(b,a%b):a;let V=[];
 for(let i=1;i<W;i++)if(gcd(i,W)===1)V.push(i);
 const gaps=V.map((x,i)=>(V[i+1]??(V[0]+W))-x), J=Math.max(...gaps),q=gaps.indexOf(J), C=V.slice(q+1).concat(V.slice(0,q+1).map(x=>x+W));if(q===V.length-1)C.splice(0,C.length,...V.map(x=>x+W));
 const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 let res=[];
 for(let N=1;N<=maxN;N++){
 let d=N&-N;if(d===N||N*J<W||N>V.length)continue;
 let c=0,passed=0,witness=null,maxcool=0;
 for(let b=0;b<(1<<d);b++)if((pc(b)&1)&&((b&1)===(J&1))){
 let A=[J];
 function go(i,k){
 if(C.at(-1)-C[i]>(N-k)*J||C.length-1-i<N-k)return;
 if(k===N){if(i!==C.length-1)return;c++;let Z=A, seen=new Set(),s;
 for(let r=0;!seen.has(s=Z.join(","));r++){
  if(Z.every(x=>x===0)){passed++;if(r>maxcool)maxcool=r;witness??={A:A.slice(),r};break;}
  seen.add(s);Z=Z.map((x,j)=>Math.abs(x-Z[(j+1)%N]));
 }
 return;}
 for(let j=i+1;j<C.length&&C[j]-C[i]<=J;j++){
  let g=C[j]-C[i];if((g&1)!==(b>>(k%d)&1))continue;
  A.push(g);go(j,k+1);A.pop();
 }
 }
 go(0,1);
 }
 res.push({N,c,passed,witness,maxcool});
 }
 return {W,maxN,J,res};
}
for(const [W,limit] of [[105,31],[165,48]]){
 const a=audit(W,limit);
 for(const q of a.res){
   if(q.N===48){if(q.c!==544||q.passed!==228||q.maxcool!==16||q.witness.r!==16)throw Error("48 census");}
   else if(q.c)throw Error("shorter parity-compatible lap");
 }
 console.log(a);
}
```

This concerns an infinite synthetic wheel tape with an exact cooled interior. It does not yet join an old anchor or preserve arbitrary mixed omissions across a seam.
