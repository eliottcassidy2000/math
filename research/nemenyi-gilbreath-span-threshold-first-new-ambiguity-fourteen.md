# The span bit first changes the answer at fourteen erasures

For the cap-ten inverse frontier, keep the known third row of the two 46-gap reference tapes and the full prime wheel. Compare two trusted promises: exact span 292, or merely span at least 292. The latter first changes the set of surviving tapes at nine erasures, as in the [earlier span-bit audit](https://github.com/eliottcassidy2000/abstract-structures/blob/b3c0037fdc022ce7f14f2140c63914d52ef0ef96/concepts/local-update-global-read/gilbreath-span-bit-sharp-failure-at-nine.md). The yes/no question “is there a rival to the two references?” lasts longer: **it first changes at 14 erasures**.

The proof first discards any longer tape whose mismatch support contains one of {8,12}, {12,16}, {41,42}. Each of these pairs already admits an exact-span rival, so that discard cannot remove a genuinely new ambiguous pattern. Of all remaining longer tapes, none is supported on fewer than fourteen erasures. Exactly seven tapes have size-fourteen support, three at span 294 and four at span 298. A separate exact-span replay on each support leaves **four** new ambiguous patterns of size fourteen:

```
0, 1, 2, 3, 12, 20, 22, 23, 26, 35, 36, 37, 38, 42
0, 1, 2, 3, 12, 25, 28, 29, 31, 35, 36, 37, 38, 42
4, 6, 7, 9, 12, 13, 17, 18, 22, 28, 30, 34, 40, 42
4, 6, 9, 11, 12, 13, 17, 18, 22, 28, 30, 34, 40, 42
```

The other three supports allow exact-span rivals already: one contains {23,24,25,26}, and two contain {4,6,9,12,13,14}. For the first newly ambiguous pattern listed, a longer witness is

```
0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294
```

It ends at 294. The endpoint sets have 47 sites, so the wheel through 47 is complete. For actual primes the wheel applies to windows starting above 47, but neither this witness nor the other longer tapes are claimed to occur consecutively among primes.

## Replay

Use the [published span-bit replay](https://github.com/eliottcassidy2000/abstract-structures/blob/b3c0037fdc022ce7f14f2140c63914d52ef0ef96/concepts/local-update-global-read/gilbreath-span-bit-sharp-failure-at-nine.md#replay) for constants, the four-input absolute-difference lookup T, and the incremental wheel masks. Replace its search and output with the following:

```js
const long=[], exact=[];
function walk(i,s,m,n,o,p,r,t,u,allow=null){
 if(i===46){
   if(Q.some(q=>new Set(Array.from(A,x=>x%q)).size===q))return;
   if(allow){if(E.length)exact.push(E.slice());}
   else long.push([Array.from(A),E.slice()]);
   return;
 }
 const h=i<3?0:216*U[i-3]+36*U[i-2]+6*U[i-1];
 for(let x=1;x<6;x++){
   const z=s+2*x,j=i-3;
   if(allow ? z+10*(45-i)<292||z+2*(45-i)>292 : z+10*(45-i)<=292) continue;
   const b=i>=3&&T[h+x]!==W[j];
   if(b&&(allow ? !allow.has(j) :
       E.length===14||(j===12&&E.includes(8))||
       (j===16&&E.includes(12))||(j===42&&E.includes(41)))) continue;
   const M=m&~bit[0][z],N=n&~bit[1][z],O=o&~bit[2][z],P=p&~bit[3][z],
         R=r&~bit[4][z],S=t&~bit[5][z],V=u&~bit[6][z];
   if(!M||!N||!O||!P||!R||!S||!V)continue;
   U[i]=x;A[i+1]=z;if(b)E.push(j);
   walk(i+1,z,M,N,O,P,R,S,V,allow);
   if(b)E.pop();
 }
}
const initial=P.map(p=>((1<<p)-1)^1);
walk(0,0,...initial);
if(long.length!==7||long.some(([,e])=>e.length!==14))throw Error("long census");
let newSets=[];
for(const [x,e] of long){
 exact.length=0;walk(0,0,...initial,new Set(e));
 if(!exact.length)newSets.push(e);
}
if(new Set(newSets.map(String)).size!==4)throw Error("new ambiguity census");
console.log(newSets);
```

This first-failure gap (nine for retaining tapes, fourteen for preserving the yes/no decision) is an example of the [support-versus-fiber distinction](https://github.com/eliottcassidy2000/math/blob/3fcadf01472edb3f7acae596034d43e2ac70661c/05-knowledge/hypotheses/HYP-2434-dimension-72-lattice-code-support-split.md): correct ambiguity can survive while the candidate list is already wrong.
