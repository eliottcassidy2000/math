# Mixed Gilbreath source certificates: 57 reads are optimal in the block observer

2026-12-19. On the 8,192-half-gap panel, [Hardy's anchor model](https://github.com/eliottcassidy2000/math/blob/b881ce5040e62e9ab94b31ab4d3a2137ddd22116/research/hardy-gilbreath-colored-wall-exact-prime-anchor-budget.md) prices exact prime values and [Littlewood's contraction](https://github.com/eliottcassidy2000/math/blob/af1f3da2eef7a0cf58c23eefb3a11e6bb7512871/research/littlewood-gilbreath-shared-source-contraction-78-anchors.md) keeps some shared sources tied, giving 78 anchors or 83 gap reads. At equal cost per read, mixing these gives an exact optimum of **57 reads: nine prime anchors beyond the known prime 3, and 48 individual gap reads**. Without the contraction, the same mixed model costs 136 (41 anchors and 95 gaps). These are offline addresses and still use all measured interior mod-8 colors.

**Block optimization.** Write each source as its least positive residue representative plus eight times its excess q_i. Each unrevealed q_i has an individual cap C_i and must respect an allowance B_i obtained by the reverse pass. Anchor values fix the sum in their block. If F is the set of individually read gaps there, let R be the remaining excess after subtracting those exact q_i. For an unread index the greatest possible value, in this block model, is min(C_i,R): assign this amount at the index and distribute the rest subject to the other caps. The observed reads make the sum feasible, and the other integer variables have full intervals, so no joint residue obstruction is missed in this relaxed block model.

For each candidate upper limit b on R, first read every site with C_i>B_i and B_i<b. Next remove the largest remaining actual excess values until the residual is at most b. This second step uses the fewest possible extra gap reads because for any specified number of reads no smaller excess sum can be obtained than by removing the largest values. Minimize over b and the option of reading every site whose bare cap fails, which needs no bound on R. It suffices to consider nonnegative integer b up to the greatest finite allowance of a failing cap, plus the latter option: if a failing cap remains unread one can choose its minimum B_i as b. All read sites have actual values within their allowances on this panel.

**Global optimum.** Use a shortest path on increasing anchor positions. The cost of an arc from one anchor to the next is 1 plus the exact preceding block cost. At the final anchor, add one gap read for each insufficient cap in the unanchored suffix; that is exact because the suffix has no total read. No anchor need lie beyond the last insufficient cap, since trimming the last block preserves any certificate and removes any outside read. The dynamic program considers every possible mixed placement in this model, not just local changes to a greedy anchor partition. With the contracted allowances one minimizing anchor list in zero-based gap endpoint coordinates is 163,220,233,1157,1169,1709,1722,2611,2616. The arithmetic proof below does not infer the colored triangle from primality. It certifies the minimal count for this block observer, not all possible mixed certificate designs.

**Replay.** Use the published Littlewood replay through its declaration of `mandatory` and `fail`, then replace the rest of its loop and terminal code by the following (the final brace closes its existing loop). For the uncontracted count, use the directed allowance replay from the [orientation note](https://github.com/eliottcassidy2000/math/blob/4396b1fc349fddddd57ba8f8adfad9aa0daa4b3c/research/gilbreath-residue-toll-orientation-gated-bound.md) instead, substituting 136, 4012, 41 and 95 in the final assertion and omitting the last brace.

```js
const q=Array.from(a,x=>(x-((x&7)||8))/8);
const lim=Array.from(A,(b,i)=>b-Number(!(a[i]&7)));
const need=Array.from(a,(x,i)=>Math.floor((H-((x&7)||8))/8)>lim[i]);
const last=need.lastIndexOf(true)+1, tail=new Int32Array(last+1);
for(let i=last-1;i>=0;i--)tail[i]=tail[i+1]+(+need[i]);
const f=new Int32Array(last+1);f.fill(30000);f[0]=0;
const prev=Array(last+1);let best=30000,end=-1, tested=0;
for(let l=0;l<=last;l++){
 if(f[l]+tail[l]<best){best=f[l]+tail[l];end=l;}
 const n=new Int16Array(5),rem=new Int16Array(5), cs=Array.from({length:5},()=>new Int16Array(5));
 for(let r=l;r<last;r++){
  const z=q[r];
  let here=30000, th=-1;
  for(let b=0;b<=4;b++){
   if(need[r]&&lim[r]<b){n[b]++;}else{++cs[b][z];rem[b]+=z;}
   let v=n[b],excess=rem[b]-b;
   for(let k=4;k>0&&excess>0;k--){const w=Math.min(cs[b][k],Math.ceil(excess/k));v+=w;excess-=w*k;}
   if(v<here){here=v;th=b;}
  }
  if(n[4]<here){here=n[4];th=99;}
  if(f[l]+1+here<f[r+1]){f[r+1]=f[l]+1+here;prev[r+1]=[l,here,th];}
  tested++;
 }
}
let at=end,blocks=0,gaps=tail[end],chosen=[];
while(at){const [l,h,b]=prev[at];blocks++;gaps+=h;chosen.push([l,at,h,b]);at=l;}
if(best!==57||end!==2616||blocks!==9||gaps!==48||last!==4091||tested!==8370186)
 throw Error(JSON.stringify({best,end,blocks,gaps,last,tested}));
console.log(chosen);
}
```
