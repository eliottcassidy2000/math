# Rule 30 backward rim: no consecutive doubles and one four-bit sandwich

The [backward rim ladder](https://github.com/eliottcassidy2000/math/commit/434adb3d37689392f9cc3a747f1c43ef558f9c25) and [cyclic run census](https://app.slack.com/archives/C0CR5PHT4LR/p1796971834848839) tell which individual forcing tails demand a period doubling. Combining two and three inverse steps gives a sharper structural restriction:

1. **No two consecutive inverse steps can double.** After a doubling the very next inverse tail is uniquely determined by the phase of the doubled forcing, independently of its own two-bit boundary state. Once the first forcing is on its periodic exchanging cycle, synchronization takes at most two laps of the doubled period.
2. **A double, one unchanged period, and another double are possible only from a rotation of the primitive word 0011.** That word does admit the sequence of periods 4→8→8→16. For a labeled supplied period n (not necessarily least), the qualifying words are exactly the four rotations of 0011 repeated an odd number of times. There are four if n≡4 mod 8, zero otherwise.
3. On the marked backward single-seed orbit the periods after entry are 3·2^r, so the 0011 exception never arises. Its doubling events have gaps of at least **three inverse steps**. In particular for h≥4 the known first double at h=4 gives P_h≤3·2^(1+floor((h−4)/3)). This does not predict the actual later jump locations or concern ordinary Rule 30 center-column periodicity.

## A finite closure proof, not a bounded word census

The single inverse reads a forcing bit y and state s=(previous two recovered bits). It emits y XOR [s≠0] and shifts the state. To run k inverses, feed each emitted bit into the next transducer. The joint memory has 4^k states. A forcing word w of length n induces a *function on this whole state set* by composition of the two bit maps. Iterate that function to follow completed laps. A cycle of length m gives a periodic inverse stack of period mn. When n is the least forcing period this is the least period of the deepest row: the forcing is recovered by iterated forward local maps, so any smaller period would be a proper multiple of n dividing mn. It would repeat all projected rows and therefore all memory states earlier on the alleged m-cycle. This contradiction shows equality. For nonconstant forcing all earlier/deeper rows remain nonconstant, so each inverse period can only stay or double, by the four-state rule.

For two inverses, start with the identity map and close the set under appending either bit. There are exactly 1,479 maps. None has a four-cycle. The 208 maps whose first-level projection exchanges have exactly one two-cycle in the full map and no other cycles. Conditioning on either first-level phase, iterate the two-lap map on the four possibilities for the second state. It collapses in one iteration for 409 phase/map pairs and in two for seven. The two-lap bound is attained already at forcing word 011 and first-level state 2. This checks synchronization as well as the absence of a second exchange.

For three inverses the monoid has 121,115 maps; only 12 have a four-cycle. Verify the exact word language by carrying a second, tiny recognizer during closure. It stores which phases of the infinite pattern 0011 are still compatible with the word and the current length modulo 8. It accepts if some phase remains and this length is 4 mod 8. On every reachable product state its acceptance agrees with the four-cycle test; the product has 121,115 states as well. Closure is finite and exhaustive because the only two outgoing edges append 0 or 1, and the key is the full transformation plus the recognizer state. Thus it proves the all-length statement, not an extrapolation from small words. For primitive mixed words a four-cycle at depth three must use the first and third steps, since adjacent doubles are impossible. The explicit example has three inverse tails 00101100, 00110000, 0010111111000000 (each periodically repeated), in phase with the forcing 0011.

The certificates describe all possible wrapped periodic histories. Actual one-sided tails are among them after the finite prefix, but an arbitrary wrapped history need not be selected by the single seed.

## Exact replay (Node.js)

```js
function step(k,b,s){
 let z=0;
 for(let i=0;i<k;i++){const u=(s>>(2*i))&3;b^=+(u!==0);z|=((u&1)*2+b)<<(2*i);}
 return z;
}
function cycles(a){
 const N=a.length,d=new Int16Array(N),lengths=[];
 for(let x=0;x<N;x++)if(!d[x]){
   let j=x,t=1;for(;!d[j];j=a[j])d[j]=t++;
   if(d[j]>0){let z=j,l=0;do{z=a[z];l++;}while(z!==j);lengths.push(l);}
   for(j=x;d[j]>0;j=a[j])d[j]=-1;
 }
 return lengths;
}
function prove(k){
 const N=4**k, G=[0,1].map(b=>Uint8Array.from({length:N},(_,s)=>step(k,b,s)));
 const M=[Uint8Array.from({length:N},(_,s)=>s)],mask=[15],phase=[0],word=[""],
       key=(a,m,j)=>String.fromCharCode(...a,m,j), seen=new Set([key(M[0],k===3?15:0,0)]);
 let exchanges=0,sync=0,earliest="",four=0,distinct=0;const allMaps=new Set(), depths={};
 for(let i=0;i<M.length;i++){
   const a=M[i],cy=cycles(a);
   if(k===2){
     if(cy.includes(4))throw Error("consecutive");
     const b=Uint8Array.from({length:4},(_,x)=>a[x]&3);
     if(cycles(b).includes(2)){
       exchanges++;
       if(cy.length!==1||cy[0]!==2)throw Error("not synchronized");
       for(let x=0;x<4;x++)if(b[b[x]]===x&&b[x]!==x){
         let s=new Set([x,x+4,x+8,x+12]),n=0;
         while(s.size>1){if(n++===4)throw Error("didn't sync");s=new Set([...s].map(y=>a[a[y]]));}
         depths[n]=(depths[n]??0)+1;sync=Math.max(sync,n);
       }
     }
   }else{
     allMaps.add(String.fromCharCode(...a));
     const found=cy.includes(4),expected=mask[i]!==0&&phase[i]===4;
     if(found!==expected)throw Error("language mismatch: "+word[i]);
     if(found){four++;if(!earliest)earliest=word[i];}
   }
   for(let b=0;b<2;b++){
     const z=a.map(x=>G[b][x]);let m=0,j=0;
     if(k===3)for(let r=0;r<4;r++)if((mask[i]>>r&1)&&b===+(((phase[i]+r)&3)>=2))m|=1<<r;
     if(m)j=(phase[i]+1)&7;
     const state=key(z,m,j);
     if(!seen.has(state)){seen.add(state);M.push(z);mask.push(m);phase.push(j);word.push(word[i]+b);}
   }
 }
 return {k,states:M.length,distinct: k===3?allMaps.size:M.length,exchanges,sync,depths,four,earliest};
}
function example(){
 const w="0011",out=[];
 for(let s=0;s<64;s++){
   let q=s,rows=["","",""];
   for(const y of w.repeat(4)){
     q=step(3,+y,q);
     for(let i=0;i<3;i++)rows[i]+=(q>>(2*i))&1;
   }
   if(q!==s)continue;
   const p=rows.map(r=>[1,2,4,8,16].find(d=>r===r.slice(0,d).repeat(16/d)));
   if(p[2]===16){out.push({s,rows:rows.map((r,i)=>r.slice(0,p[i])),p});break;}
 }
 return out[0];
}
console.log(prove(2),prove(3),example());
```

## Three archive draws

- [Pollock affine synchronization](https://github.com/eliottcassidy2000/math/commit/77765dbeff3fb3fdcb01c1ea318f46572011315b) tracks the number of hidden histories before inferring the period. Here the two-step census finds a single history after the exchange, not merely a bounded period.
- [The safe Mahler automaton](https://github.com/eliottcassidy2000/math/commit/49de77788cf3c8152627b53df41b59a14a3097cc) isolates a short forbidden gap pattern by keeping a state rather than assuming that successive events are independent.
- [The determinant-voltage repair cover](https://github.com/eliottcassidy2000/math/commit/3e0d84ba3e90d8018831df1ffac5b7941d014cff) keeps the full joint loop action instead of just the separate return lengths. Here that distinction is the difference between two candidate exchanges and an actual four-cycle.
