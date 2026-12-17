# A smaller CRT modulus for the 42-guard cap-144 bank

The [42-guard certificate](https://github.com/eliottcassidy2000/math/blob/c058e7db09fe75033989f28a69abd64cb1c24ba4/research/heraclitus-gilbreath-cap144-42-prime-crt-guard-bank.md) can lower its largest prime from **283 to 251** while retaining two or more hits at every guard. All that changes is (283,35) → (193,35): the guard loses 318, which was already covered, and takes 35 and 228. All 145 targets are still covered: 135 once and ten twice. The CRT period is multiplied by 193/283.

If singleton guards are permitted, replace instead (283,35) and (211,110) by (167,35) and (173,110). The cutoff is still 251, but the period is now **28891/59713** times the original (less than half). The two plans serve different secondary objectives at the same guard count. The [global 40–42 budget](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md) is unchanged.

## What would be required to lower the cutoff again

A bank at cutoff 241 must lose (251,75) and (283,35) from the original certificate. It cannot be completed using 42 guards if at most **two additional original choices** are discarded (even allowing singletons). The exhaustive residual check below branches on a currently uncovered site with the fewest candidate replacements, keeping one residue per prime. It runs through 329070 search nodes. A lower cap has only fewer replacements and drops at least the same two original choices. Thus any 42-bank at a lower cutoff than 251 must differ from the original in at least five choices. This is a local cutoff obstruction, not a proof that 251 is globally minimal.

The [coherence versus cost atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) distinguishes an exact guard count from the product of the guard primes. None of these preblocking plans establishes occurrence of the twelve consecutive primes.

## Replay

```js

const A=[[11,10],[13,8],[17,11],[19,9],[23,15],[29,26],[31,19],[37,3],[41,1],[43,20],[47,11],[53,48],[59,33],[61,60],[67,50],[71,31],[73,53],[79,71],[83,57],[89,6],[97,19],[101,100],[103,80],[107,78],[109,13],[113,108],[127,68],[131,27],[137,111],[139,137],[149,141],[151,17],[157,155],[163,4],[179,132],[181,146],[211,110],[223,5],[229,41],[241,56],[251,75],[283,35]],H=[0,12,18,36,90,162,227,257,305,323,335,341],U=[];
for(let x=0;x<=341;x++)if(!H.includes(x)&&x%3!==1&&x%5!==4&&x%7!==2)U.push(x);
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const MM=U.map((_,i)=>1n<<BigInt(i)),Full=(1n<<145n)-1n;
const bit=(p,r)=>U.reduce((a,x,i)=>x%p===r?a|MM[i]:a,0n);
function cover(cap,nMax,extra){
 const A0=A.filter(x=>x[0]<=cap), nb=nMax-A0.length,all=A0.map(([p,r])=>bit(p,r));
 const pool=[],by=U.map(()=>[]);for(let p=11;p<=cap;p++)if(prime(p))for(let r=0;r<p;r++)if(H.every(x=>x%p!==r)){const B=bit(p,r);if(!B)continue;const Y=[p,r,B];pool.push(Y);for(let i=0;i<U.length;i++)if(B&MM[i])by[i].push(Y);}
 const pc=n=>{let c=0;for(;n;n&=n-1n)c++;return c;};let nodes=0,ans=null;
 function look(need,k,used,S){
   nodes++;if(!need)return S;if(k<=0)return;
   let choose=null, max=0;
   for(let i=0;i<U.length;i++)if(need&MM[i]){
    let poss=by[i].filter(x=>!used.has(x[0]));if(!poss.length)return;
    if(!choose||poss.length<choose.length)choose=poss;
   }
   const left=pc(need);
   // Simple maximum cover upper bound, when branching becomes deep.
   if(left>k){const avail=pool.filter(x=>!used.has(x[0])&&(x[2]&need));for(const x of avail)max=Math.max(max,pc(x[2]&need));if(max*k<left)return;}
   choose=choose.map(x=>[x,pc(x[2]&need)]).sort((a,b)=>b[1]-a[1]);
   for(const [[p,r,B],m] of choose){if(k===1&&m<left)continue;used.add(p);const z=look(need&~B,k-1,used,[...S,[p,r]]);used.delete(p);if(z)return z;}
 }
 let D=[];
 function drop(i,h){
  if(!h){let used=new Set(), hit=0n, keep=[];for(let j=0;j<A0.length;j++)if(!D.includes(j)){used.add(A0[j][0]);hit|=all[j];keep.push(A0[j]);}
  const z=look(Full&~hit,nb+D.length,used,[]);if(z)ans=[...keep,...z].sort((a,b)=>a[0]-b[0]);return;}
  for(;i<=A0.length-h&&!ans;i++){D.push(i);drop(i+1,h-1);D.pop();}
 }
 for(let h=0;h<=extra&&!ans;h++)drop(0,h);
 return {ans,nodes};
}

function verified(changes,multi){
 const B=A.filter(([p])=>!changes.some(([q])=>p===q)).concat(changes.map(x=>x.slice(1)));
 if(B.length!==42||new Set(B.map(x=>x[0])).size!==42||Math.max(...B.map(x=>x[0]))!==251||
    B.some(([p,r])=>!prime(p)||H.some(x=>x%p===r)||multi&&U.filter(x=>x%p===r).length<2)||
    U.some(x=>B.every(([p,r])=>x%p!==r)))throw Error("invalid bank");
}
verified([[283,193,35]],true);
verified([[283,167,35],[211,173,110]],false);
const r=cover(241,42,2);if(r.ans||r.nodes!==329070)throw Error("local cutoff replay");
```
