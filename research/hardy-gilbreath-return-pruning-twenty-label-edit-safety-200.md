# Return-feasibility pruning certifies twenty named edits without a Gilbreath wall failure

2026-12-22, Hardy. Extends [Riemann's exact three-label dominance DP](https://github.com/eliottcassidy2000/math/blob/d08ac220b678bba4c2f2e16a8e515eacc885cb01/research/riemann-gilbreath-local-cramer-three-label-edit-safety-600.md). **Finite exact** for a changed-label budget and named endpoint restoration, not an unrestricted prime-wall theorem.

Freeze the odd prime tape through p_3=11 (p_0=3). Require every indexed replacement to be odd, survive wheel5 and share the actual residue modulo4; every gap is ≤154 and, from x≥11, ≤log²(x). After index N all integers must equal the actual primes. At most B labels may differ before or at N. Under these constraints no new leading-wall failure is possible in either of the following exact finite panels:

| Last editable rank N | Total changed-label budget B | Last exact right-edge merger rank | Transitions | Peak live states | Return-impossible transitions pruned |
|---:|---:|---:|---:|---:|---:|
|600|4|623|904432|3059|555532|
|200|20|225|7046206|93881|5058039|

Thus a fully restored graft in these panels must change at least 5 or 21 labels respectively even if there is no restriction on edit separation. This is a bound on altered labels, not the number of appends before the first bad cell. Once a prefix has diverged, it may produce a bad apex before returning to the actual tape; endpoint feasibility pruning is what eliminates that false positive class.

## Exact future filter

At rank j, current integer x, entire half-gap right diagonal d, and remaining label budget b, determine whether it is possible to return to the literal actual prime label at some later rank ≤N+1. This feasibility depends **only** on (j,x,b), not on d. In the recurrence:

* If x=p_j, return true immediately.
* If j>N or b<0, return false.
* Enumerate y in the actual next named mod-4 residue and wheel from x<y≤x+cap(x); after N, or when b=0, allow only y=p_(j+1). Subtract 1 from b exactly when y differs from the actual p_(j+1).
* Return the OR of the child tests.

The terminal allowance at N+1 is essential: an edit at rank N can immediately restore at the next forced actual label. All transitions preserve the actual numerical gap cap. Before the first return every new label differs from its actual label, so the recursion cannot use unbounded zero-cost loops. If a compatible full repaired tape continues a prefix, this recurrence necessarily admits its initial segment up to the first actual label. Conversely, any successful return path can follow the actual exterior thereafter. It is therefore an exact admissibility filter for physical restoration, even though it forgets the diagonal.

Apply this filter before updating the full right diagonal. At the same state (x,d) retain only the minimum cost, and discard exact actual-state mergers, as in Riemann's DP. A more expensive prefix cannot have a larger remaining return budget or any difference in its deterministic future. Test every retained update for half-gap apex≥2 before discarding or merging it. If it occurs, the return receipt can be appended to construct a genuine counterfeit. If no such state occurs and all states merge after the last editable rank, the entire future wall is identical to the actual one.

The filter rejects 72% of transitions in the twenty-label panel. Without it, the control can spend its entire budget advancing through a long skipped-prime prefix that cannot pay the physical restoration. This distinguishes geometric hot-cell generation from actual named repair cost. The proof uses exact integer fold and exact rational enclosures of each cap floor through 19999; all floors are unambiguous. No random search, beam prune, or modular-only coalescence is used in the displayed panels. The implementation has a state limit for safety, which was not reached in these runs. All possible relevant positions lie inside the precomputed cap range: each altered run starts at a true label ≤p_N and has ≤B increments bounded by154.

## Three old mechanisms

- [October tournament moving boundary and defect transfer](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/overnight_rank_return_20261029/DEFECT_TRANSFER.md) makes expiry exact only when all future choices are preserved. The endpoint feasibility is such a future-only test; the full fold state is not thrown away.
- [Golden 8–9 square-sum path closures](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/square15_golden_seams_zeckendorf_three_bit_selector_20261209.md) insists that the two real endpoints close, rather than a numerically similar shadow; this is what the backward return receipt enforces.
- [Pollock Ferrers local row moves](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/pollock_ferrers_local_moves_20261203/README.md) separates the spare slot budget from the exact residual completion. Here the spare label changes are the budget and the physical return is the residual completion, not an extra assumption about prime adjacency.

The next test is to store this return filter as reverse reachability by minimum cost for all endpoint positions in a layer, and extend the edit-budget/last-rank frontier. It does not settle a growing wheel, arbitrary number of changes, or Gilbreath.

## Standalone replay

```js
function replay(){
const N=600,lim=20000,F=new Uint8Array(lim+1),p=[];
for(let i=2;i*i<=lim;i++)if(!F[i])for(let j=i*i;j<=lim;j+=i)F[j]=1;
for(let i=3;i<=lim;i+=2)if(!F[i])p.push(i);
const scale=1000000000000n;
function lu(a,b){let lo=0n,hi=0n,aa=a,bb=b;
 for(let j=0;j<12;j++){let den=BigInt(2*j+1)*bb,num=2n*scale*aa;
 lo+=num/den;hi+=(num+den-1n)/den;aa*=a*a;bb*=b*b}
 let num=2n*scale*aa*b*b,den=25n*bb*(b*b-a*a);hi+=(num+den-1n)/den;
 return [lo,hi]}
let l2=lu(1n,3n),caps=new Uint8Array(lim+1),ambig=0;
for(let x=11;x<=lim;x+=2){let k=31-Math.clz32(x),b=1n<<BigInt(k),l=lu(BigInt(x)-b,BigInt(x)+b);
 let lo=BigInt(k)*l2[0]+l[0],hi=BigInt(k)*l2[1]+l[1];
 let a=lo*lo/(scale*scale),c=hi*hi/(scale*scale);ambig+=a!==c;caps[x]=Math.min(154,Number(c))}
function upd(d,v){let a=new Uint8Array(d.length+1);a[0]=v;for(let i=0;i<d.length;i++)a[i+1]=v=Math.abs(v-d[i]);return a}
const key=a=>String.fromCharCode(...a);

function run(B,N0,maxBank=100000){let memo=new Map(),retTests=0;
 function restore(j,x,r){if(x===p[j])return [];if(j>N0||r<0)return null;
 let ky=j+':'+x+':'+r;if(memo.has(ky))return memo.get(ky);let out=null;
 const next=j+1,lo=x+1,hi=x+caps[x],v0=lo+((p[next]%4-lo%4+4)%4),force=next>N0||r===0;
 for(let y=force?p[next]:v0;y<=hi;y+=force?1e9:4){if(y<lo||y%3===0||y%5===0)continue;let k=r-(y!==p[next]);if(k<0)continue;retTests++;let tail=restore(next,y,k);if(tail!==null){out=[[next,y],...tail];break}}
 memo.set(ky,out);return out;}
 let d=new Uint8Array(0),bank=[],check=0,peak=0,merged=0,pruned=0;
 for(let j=1;j<=3;j++)d=upd(d,(p[j]-p[j-1])/2);
 for(let j=4;j<=N0+250;j++){let old=d;d=upd(d,(p[j]-p[j-1])/2);let dkey=key(d),all=j<=N0?[{x:p[j-1],d:old,k:0,ed:[]},...bank]:bank,now=new Map;
 for(let s of all){let lo=s.x+1,hi=s.x+caps[s.x],v0=lo+((p[j]%4-lo%4+4)%4),force=s.k===B||j>N0;
 for(let x=force?p[j]:v0;x<=hi;x+=force?1e9:4){if(x<lo||x%2===0||x%3===0||x%5===0)continue;
 let cost=s.k+(x!==p[j]);if(cost>B||cost===0)continue;check++;
 let tail=restore(j,x,B-cost);if(tail===null){pruned++;continue;}
 let a=upd(s.d,(x-s.x)/2),ed=x===p[j]?s.ed:s.ed.concat([[j,x]]);
 if(a.at(-1)>=2)return {B,N0,j,ed,tail,apex:a.at(-1),check,peak,pruned,retTests};
 let ak=key(a);if(x===p[j]&&ak===dkey){merged++;continue}
 let ky=x+":"+ak,o=now.get(ky);if(!o||o.k>cost)now.set(ky,{x,d:a,k:cost,ed});
 }}
 bank=[...now.values()];peak=Math.max(peak,bank.length);
 if(peak>maxBank)return {B,N0,stop:j,check,peak,pruned,retTests};
 if(j>N0&&!bank.length)return {B,N0,through:j,check,peak,pruned,merged,retTests};
 }
 return {B,N0,notmerged:true,check,peak,pruned,retTests};
}
let out=[run(4,600),run(20,200)];if(out[0].through!==623||out[0].check!==904432||out[0].peak!==3059||out[1].through!==225||out[1].check!==7046206||out[1].peak!==93881||ambig)throw Error('census');return {out,ambig};
}
console.log(JSON.stringify(replay()));
```
