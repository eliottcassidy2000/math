# One orientation per binary grade bit: both octics with 1,604 reserved positions

The two published million-width octic shapes close with **1,604 reserved pair slots each, including the four blocked slots**. The post-rounding repair uses **600 toggles** for (16,320) and **622** for (32,192). Both original coefficient checks pass and the final reversal counts remain 45,070 and 40,926. These are constructive counts, not minima, and concern frozen probes.

The previous [one-switch-per-binary-bit result](https://app.slack.com/archives/C0CR5PHT4LR/p1797428405258049) reported 3,096 reserved positions and 660/644 toggles. The new move is to give bit d only the orientation **(−1)^d**. A fixed occupancy realizes that one orientation, while alternating signs still give a two-sided contiguous range. No second copy for the other orientation is needed.

## Why signed bits still cover every target in their interval

For any predetermined signs eps_d, the sums of optional weights eps_d·2^d form one full integer interval. On each negative bit, complement the occupancy choice: this leaves ordinary binary subset sums plus the sum of all negative weights. In particular the alternating-sign bank contains every integer between the sum of the negative bits and the sum of the positive bits, with no holes. At each step take zero if the outstanding residual is even, otherwise the sign of that bit; subtract it and divide by two. This is a bit-by-bit implementation of base −2 with signs attached to the physical moves.

At grade k, a stencil with k distinct power-of-two lags whose exponents sum to d pays exactly 2^d at grade k and zero below. Starting with (0,1,…,k−1), distribute the extra exponent sum evenly and add the remainder to the largest exponents. They stay distinct, so all physical subset sums are distinct. Low bits below k(k−1)/2 instead use small primitive unit stencils, scaled and copied as needed; for grade four use the [16-flip literal unit](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md). Each switch is reserved and initialized in its declared sign before the fractional refit and rounding.

## Exact patch

Use the [original million-width onset replay](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md). Replace the reserve loop (from `for(let k=4;k>=1;k--)` up to `let C=Array`) by this:

```js
G[4]=[[36,54,72,76],[35,59,65,79]].flatMap((R,i)=>R.flatMap(j=>[[BigInt(79-j),1-2*i],[BigInt(79+j),1-2*i]]));
 for(let k=4;k>=1;k--)for(let d=caps[k-1];d>=0;d--){
   const m=k*(k-1)/2;
   const q=Math.floor((d-m)/k),r=(d-m)%k;
   const copies=d>=m?1:2**(d%k);
   const stem=d>=m?ker(Array.from({length:k},(_,i)=>2**(q+i+(i>=k-r)))):G[k].map(([a,s])=>[2**Math.floor(d/k)*Number(a),s]);
   if(stem.reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n)*BigInt(copies)!==2n**BigInt(d))throw Error("delta "+k+" "+d);
   if(new Set(stem.map(([j])=>j)).size!==stem.length)throw Error("repeat");
   const A=Math.max(...stem.map(a=>a[0])), sign=d%2?-1:1;
   if(A>=b)return {bad:"width",k,d,A};
   let off=(seed*(17+k+d)+37*sign+3700)%(b-A);
   gadget[[k,d]]=[];
   for(let j0=0;j0<copies;j0++){
    let count=0;
    while(stem.some(([j])=>reserved.has(j+off))){off=(off+1)%(b-A);if(++count>=b-A)return {bad:"packing",k,d};}
    const plan=stem.map(([j,e])=>[j+off,e*sign]);gadget[[k,d]].push(...plan);
    for(let [j,e] of plan){reserved.add(j);if(e<0)init.add(j);}
   }
 }
```

Replace the repair loop (from `for(let k=1;k<=4;k++){` immediately following the rank check up to `if(rem.some`) by this:

```js
for(let k=1;k<=4;k++){
   let q=rem[k], begin=String(q), entries=0;
   for(let d=0;q;d++){
     if(d>caps[k-1])return {bad:k,d,pre,begin,rem:rem.map(String),used};
     const r=(q & 1n)*BigInt(d%2?-1:1);
     if(r){for(const [j,e] of gadget[[k,d]]){put(j,e);repairs++;}entries++;}
     q=(q-r)/2n;
   }
   used.push([k,begin,entries]);
 }
```

Keep the polynomial check intact and replace the result block:

```js
const result=[close(0,32n,[10,26,41,54],21),close(1,32n,[10,26,41,54],21)];
const want=[[45070,600,"-671254798540798"],[40926,622,"19169381644722321"]];
for(let j=0;j<2;j++){
 const r=result[j], [f,t,q]=want[j];
 if(r.flips!==f||r.repairs!==t||r.reserved!==1604||r.used[3][1]!==q)
  throw Error(JSON.stringify(r));
}
console.log(result);
```

The quartic residual on the second shape is positive and odd and on the first negative and even. One physical orientation per digit covers either without choosing the bank after seeing the residual. This does not change the onset or establish a consecutive-prime result.
