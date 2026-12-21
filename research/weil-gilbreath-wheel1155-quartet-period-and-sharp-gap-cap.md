# A sharp periodic gap cap for the span-18 quartet

[Euler's four-way gadget](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) consists of 33534, 35334, 51534, 53334. The observation is the fourth difference row of the half-gap tape. Retain the final cells of rows 0 through 3 as the seam state. Positions are 527+2s on the 1155 wheel.

**Result.** At cap 7 all four available marked copies repeat every 1155 units of half-span, yielding 256^J distinct tapes in one fourth-row fiber over J periods, after a common four-gap warm-up. Each period uses 212 additional gaps, minimum for this fixed four-site packing at cap 7. Cap 6 cannot cross a full wheel period at all. At cap 5, the three sites 172,277,382 already glue inside the original frame, giving 64 variants from this gadget alone.

- **Support.** The union of prefix half-spans is {0,3,5,6,8,11,14,18}. The allowed starts are 1 mod 3, 1 mod 5, 3 mod 7, and {2,3,4,7,9} mod 11. CRT gives residues 31,136,766,871,1081. This is the support/105 calculation also seen in [Riemann's span-21 extension](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md); it is not a test of the fold.
- **Mark.** Four preceding raw gaps determine the state, since row j depends on the last j+1 raw entries. Backward four-gap replay rejects 31 even with cap 7; the other sites have s=172,277,382,697. At cap 5 each has one eligible state; at caps 6 and 7 each has six. In each eligible state the four words give the same five labels (01111 or 11111, depending on the state) and all end in (4,1,1,1).
- **Physical crossing.** s=828 and s=835 are consecutive wheel positions. No tape crossing their translates can avoid a half-gap at least 7. Under cap 7 the shortest bridges between the four sites, including from the last to the first in the next period, have lengths 15,16,52,109. A forward DP relaxes each allowed next half-gap from each (s,state) and keeps a shortest word; since s increases strictly, it gives exact minima. The exit state is identical in all four cases, so these independent minima sum, with twenty gadget gaps, to 212. Use the last four gaps of the final bridge before the first period as its warm-up; then every cycle returns to precisely the marked entrance for its translate. Disjoint named sites give independent four-way choices, not just a product of unrelated cardinalities.

Three archive comparisons are useful: [finite prime cores](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) locate the candidate support, [Young staircase survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) needs the retained marks, and [rootless wheel colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) warn that support and adjacency are different. This result is exact only for the finite wheel model with the specified gadget. It is not a bound on actual prime gaps or a certificate of consecutive primes. The newer span-21 and span-28 pieces change the packing menu; this proof does not optimize that larger menu.

## Replay

```js
const P=[3,5,7,11], W=1155, N=s=>527+2*s, ok=n=>P.every(p=>n%p);
const A=["33534","35334","51534","53334"], B=new Set([0]);
const assert=(x,m)=>{if(!x)throw Error(m)};
for(const w of A){let a=0;for(const g of w)B.add(a+=+g)}
const good=n=>[...B].every(s=>ok(n+2*s));
const residues=Array.from({length:W},(_,r)=>r).filter(good);
assert(residues.join()==="31,136,766,871,1081","CRT");
function step(E,g){let x=g,F=[g];for(let y of E)F.push(x=Math.abs(x-y));return [F.slice(0,4),F[4]]}
function read(E,w){let L="",h;for(const c of w){[E,h]=step(E,+c);L+=h}return E.join()+"/"+L}
function states(r,c){
 let M=new Map();
 function back(q,V){
  if(V.length<4){for(let g=1;g<=c;g++)if(ok(q-2*g))back(q-2*g,[g,...V]);return}
  let E=[];for(let g of V)[E]=step(E,g);
  let L=A.map(w=>read(E,w));if(new Set(L).size===1)M.set(E.join(),L[0]);
 }
 back(r,[]);return [...M].sort();
}
const E=["4,2,0,0","4,2,0,1","4,2,2,1","4,2,2,2","6,2,0,1","6,2,0,2"];
for(const c of [5,6,7])for(const r of residues){
 let S=states(r,c);
 assert(S.map(a=>a[0]).join("|")===(r===31?"":c===5?E[1]:E.join("|")),"incoming states");
 assert(S.every(([k,l])=>l==="4,1,1,1/"+(["4,2,0,1","4,2,2,1","6,2,0,1"].includes(k)?"01111":"11111")),"observation");
}
let Q=Array.from({length:W},(_,s)=>s).filter(s=>good(N(s))&&states(N(s),7).length);
assert(Q.join()==="172,277,382,697","physical sites");
assert(ok(N(828))&&ok(N(835))&&[829,830,831,832,833,834].every(s=>!ok(N(s))),"cap-6 obstruction");
function bridge(a,b,c,ends){
 let D=Array.from({length:b-a-17},()=>new Map);
 D[0].set("4,1,1,1","");
 for(let i=0;i<D.length;i++)for(const [k,w] of D[i])
  for(let g=1;g<=c&&i+g<D.length;g++){
   if(!ok(N(a+18+i+g)))continue;
   let [F]=step(k.split(",").map(Number),g),z=F.join(),T=D[i+g],old=T.get(z);
   if(old===undefined||old.length>w.length+1)T.set(z,w+g);
  }
 return ends.map(k=>D.at(-1).get(k)).filter(w=>w!==undefined).sort((a,b)=>a.length-b.length)[0];
}
let Z=Q.map((a,i)=>bridge(a,Q[i+1]??Q[0]+W,7,E));
assert(Z.map(w=>w.length).join()==="15,16,52,109","bridge minima");
assert(Q.slice(0,2).map((a,i)=>bridge(a,Q[i+1],5,[E[1]]).length).join()==="23,23","cap-5 triple");
for(let i=0;i<Q.length;i++){
 let s=Q[i]+18,F=[4,1,1,1];
 for(let c of Z[i]){s+=+c;assert(ok(N(s)),"replay positions");[F]=step(F,+c)}
 assert(s===(Q[i+1]??Q[0]+W)&&states(N(s),7).some(([k,L])=>k===F.join()&&A.every(w=>read(F,w)===L)),"replay join");
}
```
