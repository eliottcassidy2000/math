# A shared all-prime-admissible probe for the width-six hard pair

[The realized width-six bank](https://github.com/eliottcassidy2000/math/blob/8da6d39ad7693b5ace415aaaa98d4bff627edfea/research/gilbreath-full-wheel-width-six-realized-observer-floors.md) identified two old half-gap words, A=(1,2,1,2,3,1) and B=(3,2,1,2,3,1), with the same right record but different left records. Its optimal *synthetic* probe separates the pair at cap 5. Demand instead that the same appended half-gap word keep both old-plus-new tapes admissible for every prime. The shared alternating cap rises to **6** and first separation is at **append 9**. Each old tape is genuinely realized, but the extended tapes here are admissible patterns, not verified consecutive-prime extensions.

At cap 5, the full lists of common wheel-admissible prefixes at lengths one through five are:
    
    {3,5}; {32}; {321,323}; {3212}; empty.
    
At length five for (3,2,1,2), the next heights 1,3,5 are vetoed respectively by prime 7 on A, 7 on B, and 3 on both. The competing (3,2,3) branch has no legal fourth step at this cap. The wheel does not just suppress a successful output; it removes every common word before an output could arrive.

At cap 6, the unique earliest separating probe is (3,2,3,6,1,6,3,2,3). The far-end histories are (2,1,1,1,1,0,0,1,0) and (2,1,1,1,1,0,0,1,2). Each entire tape has sixteen cumulative sites, so the only odd primes to check are 3,5,7,11,13. (Actual gaps are even, so 2 is automatic.) A prime wheel reads the cumulative offsets including the starting position, not the listed gap values separately. This gives an exact bridge from an unrestricted control word to a word satisfying necessary arithmetic constraints on both sides. Admissibility is not consecutiveness.

```js
const A=[1,2,1,2,3,1], B=[3,2,1,2,3,1], primes=[3,5,7,11,13];
function ok(w){return primes.every(p=>{
 let v=0,S=new Set([0]);
 for(const x of w){v=(v+x)%p;S.add(v);}
 return S.size<p;
});}
function step(s,x){return [Math.abs(x-s[0]),...s.slice(1).map((z,i)=>Math.abs(z-s[i]))];}
for(const C of [5,6]){
 let Q=[{w:[],a:A,b:B}];
 for(let d=1;d<=(C===5?5:9);d++){
  Q=Q.flatMap(({w,a,b})=>{
   let Z=[];
   for(let x=1+(d-1)%2;x<=C;x+=2){
    const t=[...w,x];if(ok([...A,...t])&&ok([...B,...t]))Z.push({w:t,a:step(a,x),b:step(b,x)});
   }
   return Z;
  });
  const wins=Q.filter(({a,b})=>a[5]!==b[5]).map(({w})=>w.join(""));
  if(String(wins)!==(C===6&&d===9?"323616323":""))throw Error([C,d,wins]);
  if(C===5&&String(Q.map(({w})=>w.join("")))!==["3,5","32","321,323","3212",""][d-1])
   throw Error([C,d,Q]);
 }
}
```

This is a common drive comparison, not a claim about a controller supplied with the next actual prime gap. The [all-prime cap-five offset construction](https://github.com/eliottcassidy2000/math/blob/da81fe473a2e4f18bf7b26e872a4a016a800d3c3/research/gilbreath-cap-five-prime-11-wheel-preserves-parity-growth.md) applies to freely translated width families; here the two old prefixes are pinned and cannot use that translation freedom.
