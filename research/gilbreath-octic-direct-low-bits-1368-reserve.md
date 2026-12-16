# Direct low bits reduce both million-width octic reserves to 1,368

Use the [one-orientation 1,604-position bank](https://github.com/eliottcassidy2000/math/blob/2d1beadcb96b4c6e010131fa08ecbd174178b833/research/fermat-gilbreath-octic-negabinary-reserve-1604.md) and the [original onset replay](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md). Replace repeated primitive low-bit copies with direct switches. Both full coefficient checks pass with **1,368 reserved pair slots** including the four initial blocked slots, and **582 / 574 repair toggles**. The old figures were 1,604 and 600 / 622. Final reversal counts remain 45,070 and 40,926. No minimality or prime-realization claim.

The high-bit support and cap list are unchanged. For the cubic low bits the direct flip costs are 10,8,8 instead of 12,24,48. For the quartic low bits they are 16,18,20,20,16,20 instead of 16,32,64,128,16,32. These two lines account for the entire 236-slot saving. To get a direct quartic payment t, take the difference of two cubic unit masks, shifting the second so the quartic readings differ by t. Cancel shared sites before reserving the physical support; reject any duplicate-sign coefficient that remains. The same principle in the [compact unit overlap note](https://github.com/eliottcassidy2000/math/blob/0a392ea3b28d89f09b5e3ddce5c80f603c2ecdf4/research/fermat-gilbreath-compact-quartic-unit-overlap-and-octic-fifth-flight.md) controls a different, literal-unit target. The [phase histogram atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/18ed0480624dbff5df5236edf77691a628bcf817/concepts/marked-integral-lattice/dyadic-phase-histogram-popcount-law.md) explains why an even bit is not forced to use the support of several separate odd units.

## Exact replay patch

Starting from the original onset code, replace the reserve loop (from `for(let k=4;k>=1;k--)` to `let C=Array`) by:
```js
const LOW={"4.2":[[0,-1],[1,1],[2,1],[3,-1],[7,1],[9,-1],[10,-1],[13,1],[14,1],[15,-1],[18,-1],[19,1],[22,1],[23,-1],[26,1],[27,-1],[28,-1],[29,1]],"4.4":[[0,1],[1,-1],[4,-1],[6,1],[12,1],[13,-1],[16,1],[17,-1],[19,-1],[20,1],[385,1],[386,-1],[388,-1],[389,1],[392,-1],[393,1],[399,1],[401,-1],[404,-1],[405,1]],"4.8":[[0,1],[1,-1],[4,-1],[6,1],[12,1],[13,-1],[16,1],[17,-1],[19,-1],[20,1],[381,1],[382,-1],[384,-1],[385,1],[388,-1],[389,1],[395,1],[397,-1],[400,-1],[401,1]],"4.16":[[86,1],[230,1],[50,1],[266,1],[14,1],[302,1],[6,1],[310,1],[88,-1],[228,-1],[40,-1],[276,-1],[28,-1],[288,-1],[0,-1],[316,-1]],"4.32":[[0,1],[1,-1],[3,-1],[4,1],[7,-1],[8,1],[14,1],[16,-1],[19,-1],[20,1],[32,-1],[33,1],[35,1],[36,-1],[39,1],[40,-1],[46,-1],[48,1],[51,1],[52,-1]],"2.1":[[0,1],[1,-1],[3,-1],[5,1],[6,1],[7,-1]],"3.2":[[0,-1],[4,1],[8,1],[17,-1],[24,-1],[31,1],[43,1],[45,-1]],"3.4":[[0,1],[1,-1],[7,-1],[9,1],[23,1],[26,-1],[28,-1],[30,1]],"3.1":[[0,-1],[1,1],[3,1],[4,-1],[7,1],[8,-1],[14,-1],[16,1],[19,1],[20,-1]],"4.1":[[43,1],[115,1],[25,1],[133,1],[7,1],[151,1],[3,1],[155,1],[44,-1],[114,-1],[20,-1],[138,-1],[14,-1],[144,-1],[0,-1],[158,-1]],"2.2":[[0,1],[1,-1],[2,-1],[3,1]]};
for(let k=4;k>=1;k--)for(let d=caps[k-1];d>=0;d--){
const m=k*(k-1)/2,q=Math.floor((d-m)/k),r=(d-m)%k;
const stem=d>=m?ker(Array.from({length:k},(_,i)=>2**(q+i+(i>=k-r)))):LOW[k+"."+2**d];
const J=Array.from({length:k+1},(_,m)=>stem.reduce((s,[j,e])=>s+BigInt(e)*ch(j,m),0n));
if(J[k]!==2n**BigInt(d)||J.slice(0,k).some(Boolean)||new Set(stem.map(([j])=>j)).size!==stem.length)throw Error("bad stem");
const width=Math.max(...stem.map(([j])=>j)),sg=d%2?-1:1;if(width>=b)return {bad:"width"};
let pos=(seed*(17+k+d)+37*sg+3700)%(b-width),tries=0;
while(stem.some(([j])=>reserved.has(j+pos))){pos=(pos+1)%(b-width);if(++tries>=b-width)return {bad:"packing"};}
const plan=stem.map(([j,e])=>[j+pos,e*sg]);gadget[[k,d]]=plan;for(let [j,e] of plan){reserved.add(j);if(e<0)init.add(j);}
}
```

Replace the post-rank-check repair loop up to `if(rem.some` by:
```js
for(let k=1;k<=4;k++){
let q=rem[k],begin=String(q),entries=0;
for(let d=0;q;d++){if(d>caps[k-1])return {bad:k,d,begin,pre,used};
const r=(q&1n)*BigInt(d%2?-1:1);if(r){for(let [j,e] of gadget[[k,d]]){put(j,e);repairs++;}entries++;}q=(q-r)/2n;
}used.push([k,begin,entries]);
}
```

Keep the original direct polynomial check. Use the following final calls and assertions:
```js
const out=[close(0,32n,[10,26,41,54],9),close(1,32n,[10,26,41,54],15)];
for(let j=0;j<2;j++){
 const r=out[j], [flips,repairs,quartic]=[[45070,582,"4522216186689443"],[40926,574,"243944629970683"]][j];
 if(r.flips!==flips||r.repairs!==repairs||r.reserved!==1368||r.used[3][1]!==quartic)throw Error("certificate");
}
console.log(out);
```

Both quartic residuals are odd, so the lowest switch really fires. Seeds 9 and 15 were selected by finite search after defining the common low-bit bank; the direct check was then rerun with these exact seeds and no changes to the target. The [three-slab atlas result](https://github.com/eliottcassidy2000/math/blob/9565fd508f78a1b22409a93482f2dc0f1feb3128/research/gilbreath-three-slab-cubic-interval-two-spacing-transitions.md) gives a contrasting budget: a large interval can be attained by many switches, while this problem tests how few sites are needed to preserve a specific bank and fit specific residuals.
