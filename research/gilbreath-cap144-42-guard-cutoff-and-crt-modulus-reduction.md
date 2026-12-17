# A smaller CRT modulus for the 42-guard cap-144 bank

The [42-guard certificate](https://github.com/eliottcassidy2000/math/blob/c058e7db09fe75033989f28a69abd64cb1c24ba4/research/heraclitus-gilbreath-cap144-42-prime-crt-guard-bank.md) can lower its largest prime from **283 to 251** while retaining two or more hits at every guard. All that changes is (283,35) → (193,35): the guard loses 318, which was already covered, and takes 35 and 228. All 145 targets are still covered: 135 once and ten twice. The CRT period is multiplied by 193/283.

If singleton guards are permitted, replace instead (283,35) and (211,110) by (167,35) and (173,110). The cutoff is still 251, but the period is now **28891/59713** times the original (less than half). The two plans serve different secondary objectives at the same guard count. The total cost optimum is now known to be 40; see the independent comparison below.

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

## Comparison after the exact 40-guard result

A [concurrent 40-prime matching certificate](https://github.com/eliottcassidy2000/math/blob/c14c407cae6f6e6dcff74d50154a2f8b83e47631/research/gilbreath-cap144-exact-40-crt-guards.md) closes the guard-count minimum. The 42-row results above price a different objective: using smaller **largest** primes. For the published 40-row certificate, fix its 17 promoted guards and enumerate the rainbow perfect matchings on the residual 46 sites. There are exactly five. Every matching needs prime 313 or larger, and 313 is sufficient. In this enumeration only differences ≤341 matter, so all possible pair colors are included. The smallest-product matching uses 313 and changes just two guards relative to the published certificate: (277,8),(199,92) → (283,8),(193,92). This multiplies the 40-row modulus by 54619/55123. Even the 42-row plan with the two singleton replacements has about 23,399 times this improved 40-row modulus. The smaller largest prime is therefore not a smaller product. Neither the 313 cutoff nor the optimized 40-row modulus is asserted globally: the 17 promoted guards were fixed.

```js

const H=[0,12,18,36,90,162,227,257,305,323,335,341],F=[[3,1],[5,4],[7,2]],A=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,17],[37,4],[41,38],[43,38],[47,37],[53,47],[61,3],[67,21],[71,42],[79,53],[89,35]],P=[[149,96],[97,95],[191,60],[113,108],[137,63],[173,87],[197,123],[151,146],[131,16],[157,101],[83,75],[59,6],[181,71],[103,77],[73,27],[101,64],[127,61],[313,5],[107,62],[109,13],[139,68],[277,8],[199,92]];
const U=Array.from({length:342},(_,x)=>x).filter(x=>!H.includes(x)&&![...F,...A].some(([p,r])=>x%p===r));
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const Q=Array.from({length:342},(_,i)=>i).filter(p=>p>7&&prime(p)&&!A.some(x=>x[0]===p));
const C=U.map(()=>[]);
for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)for(let k=0;k<Q.length;k++){let p=Q[k];if((U[j]-U[i])%p||H.some(x=>x%p===U[i]%p))continue;C[i].push([j,k]);C[j].push([i,k]);}
function search(cap){
 const full=(1n<<BigInt(U.length))-1n, used=new Set(),R=[];let nodes=0;
 const bit=U.map((_,i)=>1n<<BigInt(i));
 function go(M){nodes++;if(!M)return true;
 let best=null,i0=-1;
 for(let i=0;i<U.length;i++)if(M&bit[i]){
 const S=C[i].filter(([j,k])=>Q[k]<=cap&&(M&bit[j])&&!used.has(k));if(!S.length)return false;
 if(best===null||S.length<best.length){best=S;i0=i;if(best.length===1)break;}}
 for(const [j,k] of best){used.add(k);R.push([Q[k],U[i0]%Q[k]]);
 if(go(M^bit[i0]^bit[j]))return true;R.pop();used.delete(k);}
 return false;
 }
 return [go(full),R,nodes];
}

const bits=U.map((_,i)=>1n<<BigInt(i)),M=(1n<<BigInt(U.length))-1n,seen=new Set(),T=[];
let ways=0, best=P.reduce((z,[p])=>z*BigInt(p),1n);
function enumerate(m,prod){
 if(!m){ways++;if(prod<best)best=prod;return;}
 let i0=-1,V=null;
 for(let i=0;i<U.length;i++)if(m&bits[i]){
  const v=C[i].filter(([j,k])=>(m&bits[j])&&!seen.has(k));
  if(!v.length)return;
  if(!V||v.length<V.length){V=v;i0=i;if(v.length===1)break;}
 }
 for(const [j,k] of V){seen.add(k);enumerate(m^bits[i0]^bits[j],prod*BigInt(Q[k]));seen.delete(k);}
}
enumerate(M,1n);
if(search(311)[0]||!search(313)[0]||ways!==5||best*55123n!==P.reduce((z,[p])=>z*BigInt(p),1n)*54619n)throw Error("matching objectives");
```
