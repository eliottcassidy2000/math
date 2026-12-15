# One raw gap bit certifies the finite 248-gap guard

The [two-sided depth-172 guard certificate](https://github.com/eliottcassidy2000/math/blob/a9bad258f325a7045d59aa9fbd6c3569fa4b7ef7/research/weil_gilbreath_248_guard_bidirectional_steps_eight_exact_marks.md) assumes a folded magnitude envelope. Here we do **not** assume any folded heights at all. Use the actual fixture around prime 191,913,031, source offsets −242 through +120, thus enough to determine every depth-172 and later guard cell. Keep only:
- the two exact outer endpoints;
- the ordered source residues modulo 56 and exclusion of multiples of 3 and 5;
- strict increase;
- **one bit: the raw gap ending at offset 0 exceeds 24.**

There are 1,216 ordered integer lifts before the bit, and 480 after it. **All 480 pass the original full stepped guard** (baseline and the three terraces), and the seven depth-172 ceilings at +11,+43,+96,+97,+104,+106,+107 are all proved: respectively 56,24,6,6,8,6,6. Each ceiling is attained by the actual input. The possible incoming gaps after the bit are 80, 192 and 248, not just 248. Without the bit 64 lifts fail; every failure has gap 24, although many lifts with gap 24 also pass. The first-row data contain no assertion that the other lifts consist of consecutive primes.

## Two sharp variants

**Replace the raw magnitude bit by the valley's opposite, a peak.** Keep the two strict adjacent-gap comparisons making the marked gap greater than both neighbors. They are the comparisons ending at offsets 0 and 1; the reference gaps at −1,0,1 are 16,248,16. Exactly 416 lifts survive; all pass and give the same seven ceilings. Among fixed banks of observed *raw adjacent comparison signs*, this pair is necessary, and uniquely so at size two. Moving only source slot 0 by −224 produces a bad lift with exactly one changed comparison sign, the one ending at 1. Moving only slot −1 by +224 produces another bad lift with exactly one changed sign, the one ending at 0. Both obey the residue, span and divisibility observations. Keeping only one of the two signs leaves 32 failed lifts. This comparison-sign alternative does not claim those signs are consequences of the unaugmented wheel data.

**Use a different wheel instead of the bit.** Keep the two endpoints and the ordered residues modulo 126, and exclude multiples of 5. There are seven lifts, all passing the guard and giving the same seven ceilings, even though the satellite +98 depth-172 height can be 0 rather than 4. The satellite's actual height is not a necessary observable when the alternatives share source constraints. A modulus of 210 with exclusions for 11 and 13 is not automatically stronger: it leaves six lifts, one of which fails the baseline at −1 with height 16. The moduli do not divide each other.

## Exact enumeration

The [residue-and-span coalescence method](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md) fixes both inner labels and obtains an identical strip. Here write each lift as the minimum positive-residue staircase plus a nondecreasing sequence of wheel steps. The outer span fixes the final number of steps. A backwards suffix table eliminates paths with no extension; enumerate the remaining paths, optionally testing the raw gap or comparison marks, and fold with shared source choices. This is the deep counterpart of the [marked-gap span budget](https://github.com/eliottcassidy2000/each-problem/blob/631fe9e9196e2626e71b609d116743bfcb899e44/gilbreath/wheel-span-and-shared-gap-height-bounds.md), with the [rootless wheel loss ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) keeping wheel information distinct from an actual prime law. [Shared toll and contrast examples](https://github.com/eliottcassidy2000/math/commit/c4584f3e17d59bd73f30fda1f5b7487dd05d09a9) show why it is safer to test the coupled lifts rather than impose independent depth-172 caps. Nothing here bounds an arbitrary moving prime window.

```js
function lift(A,M,Q,fixed=[],signprefix=0,G=null){
 const n=A.length-1,R=[A[0]],S=A.slice(2).map((x,i)=>Math.sign(x-2*A[i+1]+A[i]));
 for(let i=1;i<=n;i++) R.push(R.at(-1)+1+(A[i]-A[i-1]-1)%M);
 const K=(A[n]-R[n])/M,C=Array.from({length:n+1},()=>Array(K+1).fill(false));
 const ok=(i,x)=>Q.every(q=>x%q)&&(!fixed.includes(i-242)||x===A[i]);
 C[n][K]=true;
 for(let i=n-1;i>=0;i--)for(let k=K,s=false;k>=0;k--){s=s||C[i+1][k];C[i][k]=s&&ok(i,R[i]+M*k);}
 const T=[A[0]],out=[];
 function rec(i,k){if(i>n){out.push(T.slice());return;}
  for(let b=k;b<=K;b++)if(C[i][b]){
   const x=R[i]+M*b;
   if(i===242 && G!==null && (typeof G==='function'?!G(x-T.at(-1)):x-T.at(-1)!==G))continue;
   if((signprefix===1 || Array.isArray(signprefix)&&signprefix.includes(i-242)) && i>=2 && Math.sign(x-2*T[i-1]+T[i-2])!==S[i-2])continue;
   T.push(x);rec(i+1,b);T.pop();
  }
 }rec(1,0);return out;
}

const fold=T=>T.slice(1).map((x,i)=>Math.abs(x-T[i]));
const F=[11,43,96,97,104,106,107], G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const N=[...F,16,17,98];
function scan(A,M,Q,fixed=[],S=0,mark=null){
const L=lift(A,M,Q,fixed,S,mark),max=N.map(()=>-Infinity),min=N.map(()=>Infinity),bad=[];let nBad=0;
for(const b of L){let r=b,w=0;for(;w<172;w++)r=fold(r);
for(let i=0;i<N.length;i++){const x=r[N[i]+70];max[i]=Math.max(x,max[i]);min[i]=Math.min(x,min[i]);}
let hit=[];
for(let d=0;d<=63;d++){
 for(let j=-69+d;j<=120;j++) if(d>=G(j)&&d<=Math.max(G(j),G(j-1))&&r[j+70-d]>4) hit.push([j,d,r[j+70-d]]);
 r=fold(r);
}
if(hit.length){nBad++;if(bad.length===0)bad.push({hit,dif:b.flatMap((x,i)=>x!==A[i]?[[i-242,x-A[i]]]:[])})}
}return {M,Q,fixed,S,mark,n:L.length,nBad,min,max,bad};
}
const p=[];for(let x=191903031;x<=191918031;x+=2){
 let q=3;while(q*q<=x&&x%q)q+=2;if(q*q>x)p.push(x);
}
const k=p.indexOf(191913031), A=p.slice(k-242,k+121);
const assert=x=>{if(!x)throw Error("replay failure")};
assert(A.length===363 && A[241]===191912783);
const out=[];
for(const [M,Q,S,mark,n,b] of [
 [56,[3,5],0,null,1216,64], [56,[3,5],0,x=>x>24,480,0],
 [56,[3,5],[0,1],null,416,0], [56,[3,5],[0],null,768,32],
 [56,[3,5],[1],null,832,32], [126,[5],0,null,7,0],
 [210,[11,13],0,null,6,1]
]){
 const r=scan(A,M,Q,[],S,mark);out.push(r);
 assert(r.n===n&&r.nBad===b);
 if(!b)assert(r.max.slice(0,7).join()==="56,24,6,6,8,6,6");
}
assert(out[1].min.at(-1)===0&&out[5].min.at(-1)===0);
const signs=B=>B.slice(2).map((x,i)=>Math.sign(x-2*B[i+1]+B[i]));
const ss=signs(A);
for(const [i,d,j] of [[242,-224,1],[241,224,0]]){
 const T=A.slice();T[i]+=d;
 assert(T.every((x,k)=>x%3&&x%5&&(x-A[k])%56===0&&(!k||x>T[k-1])));
 assert(signs(T).flatMap((x,k)=>x!==ss[k]?[k+2-242]:[]).join()===String(j));
 let r=T;for(let t=0;t<172;t++)r=fold(r);
 assert(i===242?r[67+70]===6:r[-1+70]===30);
}
```
