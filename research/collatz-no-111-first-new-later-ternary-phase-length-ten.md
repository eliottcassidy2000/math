# The first new ternary phase from a later Collatz landing appears at reverse length 10

This follows [Fermat’s depth-64 × reverse-8 census](https://github.com/eliottcassidy2000/math/blob/3387c99cb9991a9d784bbf7b71029bbcddfc4547/research/fermat-collatz-no-111-sharp-64-8-dyadic-ternary-fresh-join-census.md). Keep the 74,130 dyadic classes with no 111 and no forward drop through 64. At reverse length 9, all conditional phases still occur already at the seed. At reverse length **10**, a nonzero landing gives **11 genuinely new phases modulo 729** on each of the 44,719 classes not already entirely covered. The first witness can land after just one forward step.

For n≡273 mod 729, the first shortcut y=(3n+1)/2 has a fresh smaller source
```
z=(512n−537)/729.
```
The reverse word from y to z is `0010111111`, so its first edge is even rather than the actual odd predecessor. The forward numerator from z under the reversed word is 2187z+2123, with denominator 1024; substitution gives y. (The factor 2123 follows from the word; equivalently 1024y−2187z=2123.) The phase 273 is absent from the entire ten-step bank at the seed.

| Reverse budget | Common ternary modulus on residual dyadic classes | Seed-only phases | All landing phases | Combined classes certified |
|---:|---:|---:|---:|---:|
| 8 | 81 | 37 | 37 | 4,036,894 of 6,004,530 |
| 9 | 729 | 335 | 335 | 36,421,484 of 54,040,770 |
| 10 | 729 | 335 | 346 | 36,913,393 of 54,040,770 |
| 11 | 2187 | 1013 | 1046 | 111,097,931 of 162,122,310 |
| 12 | 2187 | 1013 | 1055 | 111,500,402 of 162,122,310 |

The new budget-10 phases are 60, 141, 222, 273, 303, 384, 465, 546, 592, 627, 708. At budget 12 the early-landing bonus is 42 phases modulo 2187. The conditional masks were compared as bitsets across all early survivor prefixes, not merely by counting their sizes. Any later forward odd count of at least the reverse budget makes that landing either wholly admissible or wholly inadmissible on a dyadic class. The separate [whole-dyadic census](https://github.com/eliottcassidy2000/math/blob/0865a986e2eeac56b2266ba263dff977c3fb79c8/research/collatz-triple-free-depth-64-two-suffix-smaller-join-motifs.md) accounts for the other 29,411 classes.

For all budgets ≤12, an expanding reverse slope could produce a smaller source only below 5,892; a strictly contracting slope is guaranteed to produce a smaller source, when integral, above 763, using the same carry bound as the depth-8 proof. Both are far below 27,584,393,904,123, the least positive dyadic representative. Equal-slope cases use the exact intercept. Thus the table concerns actual lifts, not just eventual residues.

## Replay
```js
function early(R){
 const P=[1n],Q=[1n]; for(let j=1;j<=3*R;j++){P.push(P.at(-1)*3n);Q.push(Q.at(-1)*2n);}
 const masks=new Map;
 const gcdInv=(a,m)=>{let b=m,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}return (u%m+m)%m;};
 const D=Number(P[R]);
 const root=new Uint8Array(D);
 function mark(n,k,C,incoming,B) {
  function walk(a,b,s,e){
   if(s>k&&a<=Q[n]*P[s]&&(a<Q[n]*P[s]||b<0n)){
    if(b%P[k]===0n){const m=P[s-k],z=((-b/P[k])*gcdInv(a/P[k],m)%m+m)%m;
      for(let i=Number(z);i<D;i+=Number(m))B[i]=1;}
   }
   if(e===R)return;
   walk(2n*a,2n*b,s,e+1);
   walk(2n*a,2n*b-Q[n]*P[s],s+1,e+1);
  }
  if(n===0||incoming===1)walk(2n*P[k],2n*C,0,1);
  if(n===0||incoming===0)walk(2n*P[k],2n*C-Q[n],1,1);
 }
 mark(0,0,0n,-1,root);
 function scan(w,k,r,c,B){
  const n=w.length;
  if(k>=R){masks.set(w,B);return;}
  for(let t=0;t<2;t++){
   if(t&&r===2||P[k+t]<=Q[n+1])continue;
   const W=w+t,K=k+t,C=t?3n*c+Q[n]:c,next=B.slice();
   if(K<R)mark(n+1,K,C,t,next);
   scan(W,K,t?r+1:0,C,next);
  }
 }
 scan("",0,0,0n,root);
 const extras=[...masks].map(([w,a])=>[w,a.reduce((s,z,i)=>s+(z&&!root[i]?1:0),0),a.findIndex((z,i)=>z&&!root[i])]);const M=[...masks].map(([w,a])=>[w,a.reduce((x,y)=>x+y),[0,1,2].map(z=>a.reduce((x,y,j)=>x+(j%3===z?y:0),0))]);
 const masksA=[...masks.values()]; if(masksA.some(a=>a.some((z,i)=>z!==masksA[0][i])))throw Error('not same');const u=Array.from({length:R+1},(_,k)=>3**k).find(h=>masksA[0].every((x,i)=>x===masksA[0][i%h]));return {u,list:[...masksA[0].slice(0,u).keys()].filter(i=>masksA[0][i]&&!root[i]),extras,mod:D,root:root.reduce((x,y)=>x+y),M,P:[...masks].map(([w,a])=>[w,Array.from({length:R+1},(_,k)=>3**k).find(h=>a.every((x,i)=>x===a[i%h]))]), rootP:Array.from({length:R+1},(_,k)=>3**k).find(h=>root.every((x,i)=>x===root[i%h]))};
}

const data=[8,9,10,11,12].map(early);
const summary=data.map(a=>[a.u,a.root/(a.mod/a.u),a.M[0][1]/(a.mod/a.u)]);
if(JSON.stringify(summary)!=="[[81,37,37],[729,335,335],[729,335,346],[2187,1013,1046],[2187,1013,1055]]")throw Error(JSON.stringify(summary));
console.log(data[2].list);
```
