# 726,960 minimum-bridge wheel blocks with the same entire Gilbreath wall

The [40-bridge wheel witness](https://github.com/eliottcassidy2000/math/blob/ea741265d649b803b4b62f375f0abd357120dbd8/research/gilbreath-wheel-single-letter-thirty-and-sharp-bridge-cost.md) has normalized length 256, total 1155, and fixed initial phase after the raw 4. Its raw gap counts are 127,20,89,20 at 6,10,12,14. We retain the full driver at the attachment seam, not just the cap on wall height. This uses the [guarded wall waveform register](https://github.com/eliottcassidy2000/math/blob/b9bdd5db5f3d7c0e941e234b7e213d8f8e87c55a/research/gilbreath-arbitrary-hidden-waveforms-and-two-history-driver-inversion.md) and the [Ferrers marked-endpoint comparison](https://github.com/eliottcassidy2000/math/blob/55a1ad987700c50e504de584f75afec7667d1e95/05-knowledge/results/tournament_ferrers_hall_smith_catalan_and_ramp_walk_20261210.md) as distinct carriers.

## Local defect compatibility

Swap distinct adjacent gaps at zero-based positions i,i+1 without crossing the block boundary or changing gap 0. Wheel legality reduces to one test: the new intermediate residue must be eligible. The remaining endpoints and every gap count are unchanged.

In the cyclic difference strip, compare the original row with the row for one swap. Record each row's exact defect support up to the first row of equality. Say two swaps conflict if at some common row their defects overlap or occupy neighboring cells (including the periodic seam). If swaps do not conflict, their joint row is obtained by overlaying their separate defects on the original row, at every time. Induct on time: a difference cell reads two neighboring inputs, and a nonconflicting row guarantees that both inputs come from the baseline and at most one defect. So each output change is exactly the corresponding single-defect update. This is an integer local identity, not linear superposition of absolute differences.

## Exact census and arbitrary block choices

There are 34 admissible nontrivial single swaps of the marked block. All 34 preserve the wall. Of these, 25 have defects that disappear by row 15 *without changing a single driver at the attachment seam*. These are the candidates in the conflict graph. The other nine disappear at row 255 and are not used in the simultaneous family.

The 25-candidate graph has 17 edges. Its component sizes are 1,1,1,5,3,11,2,1; the independent-set counts are 2,2,2,13,5,233,3,2, giving exactly **726,960** certified edited blocks. The largest independent set has size **16**, and there are two such sets. This is an exact maximum for these single-swap noninteraction certificates, not an upper bound on every multi-edit wall alias. The 25 candidate input pairs are all disjoint as input addresses. Thus distinct independent sets give distinct blocks and retain the same gap multiset.

Each block starts and ends at the same wheel residue. Defects can run left by at most one address per row, last at most 15 rows, and have their rightmost initial index at most 252 and their leftmost at least 34. Hence no defects of neighboring blocks interact and no defect reaches the original wall. Concatenating arbitrary choices of the 726,960 blocks therefore yields synthetic infinite tapes, periodic or not, with exactly the same entire wall as the original: after its reset it rises only at 3,8,10 and remains 1 thereafter. This gives at least log₂(726,960)/256 ≈ 0.07606 bits per gap in the hidden block choice. It is a lower bound on indistinguishability, not a claim that all hidden tapes come from swaps.

The **exact worst-case physical read cost is 25 raw gap probes** to decode one block in this family, even adaptively given the wall, the multiset, the marked phase and all other blocks. On the no-swap block, each of the 25 singleton alternatives can be ruled out only by reading one of its two distinct gap positions. All these pairs are disjoint. Conversely, one read per pair yields its swap bit directly.

## Prime obstruction retained by every edit

This family is still explicitly synthetic. Before any editable index arrives, the twentieth gap after the initial 4 completes all residues modulo 13 among the named prime candidates. Thus *every* tape in the family fails the same prime-tuple test above 13. No amount of these late invisible editing choices repairs that first obstruction. In particular the large alias family gives neither prime occurrences nor a leading-wall proof.

## Replay

```js
const len=256,ok=x=>[3,5,7,11].every(p=>x%p), row=h=>h.map((x,i)=>Math.abs(x-h[(i+1)%h.length]));
function sw(w){const orig=[w],pos=[23];for(let i=0;i<len;i++){orig.push(row(orig[i]));pos.push((pos[i]+2*w[i])%1155);}
function walls(rows){let a=4,x=1,y=[];for(let t=0;t<len;t++){x=Math.abs(x-a);y.push(x);a=Math.abs(a-2*rows[t][0]);}return {y,a,x}}
const W=walls(orig), results=[], safe=[];
for(let i=1;i<len-1;i++){if(w[i]===w[i+1]||!ok((pos[i]+2*w[i+1])%1155))continue;
 const s=w.slice();[s[i],s[i+1]]=[s[i+1],s[i]];
 let rows=[s],t=0;while(t<len&&rows[t].some((v,j)=>v!==orig[t][j])){rows.push(row(rows[t]));t++}
 const X=walls(rows.slice(0,t).concat(orig.slice(t)));
 const info={i,t,equal:X.a===W.a&&X.y.join()===W.y.join(),noTap:rows.slice(0,t).every((a,k)=>a[0]===orig[k][0])};
 results.push(info);if(info.noTap)safe.push({...info,R:rows});
}return {orig,W,results,safe};}
const ck=x=>{if(!x)throw Error("swap replay failed")};
const w=[3,6,3,3,3,6,6,3,6,3,3,7,6,6,3,3,3,6,6,3,6,5,3,3,3,6,3,3,3,6,6,3,6,3,3,7,6,6,3,3,3,6,3,3,3,5,6,3,3,3,6,3,6,6,6,3,6,3,3,7,6,6,3,5,3,3,6,3,6,6,3,3,3,7,5,3,6,6,3,7,3,6,3,5,3,3,7,3,6,3,3,3,6,6,3,6,3,3,5,3,6,6,3,6,3,3,7,5,3,3,7,3,6,3,3,3,6,6,3,6,3,3,5,3,7,3,5,6,3,7,5,3,3,7,3,3,6,3,5,6,6,3,3,3,6,3,3,3,7,3,5,6,3,3,7,6,6,3,3,3,5,6,3,6,6,3,3,3,6,3,3,7,3,3,5,6,3,3,7,6,6,3,3,5,3,7,3,5,6,3,3,3,6,6,3,6,6,3,6,3,7,3,6,6,6,3,6,3,3,3,5,6,3,3,3,6,3,3,3,6,6,3,7,3,6,3,6,6,3,6,6,3,5,6,6,3,6,6,3,6,6,6,7,6,6,3,6,6,3,6,6,3,5,6,7,5];
ck(w.length===256&&w.reduce((a,b)=>a+b,0)===1155&&w[0]===3);
const r=sw(w), S=r.safe, n=S.length;
ck(r.results.length===34&&r.results.every(x=>x.equal)&&n===25);
const P=S.map(s=>s.R.map((row,t)=>row.flatMap((a,i)=>a!==r.orig[t][i]?[i]:[])));
let adj=Array(n).fill(0);
for(let i=0;i<n;i++){
 ck(S[i].i>=34&&S[i].i<=251&&S[i].t<=15);
 if(i)ck(S[i].i-S[i-1].i>=2);
 for(let j=0;j<i;j++){
  let bad=false;
  for(let t=0;t<Math.min(P[i].length,P[j].length)&&!bad;t++){
   const A=new Set(P[i][t]);bad=P[j][t].some(k=>A.has(k)||A.has((k+1)%256)||A.has((k+255)%256));
  }
  if(bad){adj[i]|=1<<j;adj[j]|=1<<i;}
 }
}
const memo=new Map();
function count(m){
 if(!m)return [1,0,1];
 if(memo.has(m))return memo.get(m);
 const bit=m&-m,i=31-Math.clz32(bit),rest=m^bit;
 const x=count(rest),y=count(rest&~adj[i]),mmax=Math.max(x[1],y[1]+1);
 const v=[x[0]+y[0],mmax,(x[1]===mmax?x[2]:0)+(y[1]+1===mmax?y[2]:0)];
 memo.set(m,v);return v;
}
ck(count((1<<n)-1).join()==="726960,16,2");
let p=4,T=[0,4];for(let i=0;i<20;i++){p+=2*w[i];T.push(p);}
ck(new Set(T.slice(0,-1).map(x=>x%13)).size===12&&new Set(T.map(x=>x%13)).size===13);
console.log({legalSwaps:r.results.length,short:n,family:count((1<<n)-1)});

```
