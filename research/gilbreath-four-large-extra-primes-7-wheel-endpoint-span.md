# Four large extra primes on the 7# Gilbreath wheel

Start from the sieve primes 2, 3, 5, 7 and add any four distinct primes exceeding **202**. Retain the sieve primes themselves and all remaining nonsieved integers above the base-prime prefix, in increasing order. In the absolute-difference array, the leading 1 survives forever and the first fold with entire tail in {0,2} is **40**, counting the gap row as fold zero. The cutoff 202 is sufficient, not claimed minimal. This is a sieve-wheel result, not a proof for consecutive primes.

## Endpoint-span lemma

Suppose the doubly infinite periodic gap row, with any at most \(k-1\) old-site deletions, is binary (in {0,2}) by fold \(L\). For exactly \(k\) deleted old sites \(u_1<\cdots<u_k\), index the first merged gap by zero in the new gap row. The last merged gap has index
\[
m=u_k-u_1-(k-1).
\]
A distance \(d\) between consecutive deleted sites contributes \(d-1\) new gap slots to the span, including \(d=1\) when the two deletions share a merge.

At any depth \(t\ge L\), a nonbinary entry must read both extreme merged gaps. Without either extreme merge, restore one deleted site from that merge: the cell reads the same finite sequence of gaps, but now from a perturbation with at most \(k-1\) deletions. In particular, if \(m>L\), all depth-\(L\) cells are binary and stay binary. Thus one can prune on the **total** spacing sum \(u_k-u_1\le L+k-1\), not merely on each individual separation. At fold \(t\), starting at the left edge of the evolving exceptional block, only indices \(m\) through \(t\) can be nonbinary once \(t\ge L\).

For 7#, the [three-deletion census](https://github.com/eliottcassidy2000/math/blob/23b8b196820470784e644995fbe814612c1c6863/research/gilbreath-three-large-extra-primes-sharp-7-11-wheel-locks.md) gives \(L=36\). There are \(\binom{39}{3}=9{,}139\) spacing triples per old phase, hence **438,672** close placements. None survive fold 40. The wider independent search with each spacing at most 37 agrees, testing **2,431,344** placements. In the 48-gap period starting at old site index 0 (integer 1), delete old sites **27, 28, 29, 36**. The fold-39 witness reads 40 gaps (41 survivors) from old site 20 through old site **64**; the apex is **4**.

## Transfer, sharpness, and the actual-prime obstruction

In the augmented sieve, take a gap-tail cell at depth \(H\) starting at a surviving old site. Its \(H+2\) surviving input sites all lie among the first \(H+k+2\) old sites from that start if no more than \(k\) of those old sites disappear. If every added prime exceeds the maximum physical span of these \(H+k+1\) old gaps, each can delete at most one of their sites. The endpoint-span lemma therefore applies to every such cell. The initial sieve-prime prefix and the early genuine gaps used for the leading \(1\) are checked directly. Beyond the first 1, every initial prefix-touching dependency window starts at an odd position; to certify those windows as binary at depth \(H\), it is enough to check the base finite prefix with enough extra sites to include the first purely periodic window. The early sites verified in each replay are all below the added primes. After lock, binary adjacent differences stay binary and \(|1-0|=|1-2|=1\).

For sharpness, take a replayed nonbinary depth-\((H-1)\) cell and its finite input window. It must meet every deletion, since \(H-1\ge L\); otherwise the lower-deletion result would make it binary. Translate the physical window by a multiple of the base primorial and assign its deleted sites bijectively to the added primes. CRT realizes the specified divisibilities. The entire old window is shorter than every added prime, so no assigned prime can delete an additional site in it. Choose the translate past the retained prime prefix. The thresholds are sufficient bounds, not claims of the smallest eligible added-prime cutoff.

The same certificate works for any larger sieve bank with the same checked prefix and at most four deletions in each tested old window, regardless of the total number of added primes. But a fixed deletion budget on a fixed wheel **cannot** hold for all true prime windows: take an arbitrarily long old-wheel block and use separate large primes and CRT to make every old site in it composite. Place the block arbitrarily far out. The consecutive-prime gap straddling it contains all those missing old sites. This rules out direct transfer by a uniform deletion cap, not a more selective argument about which patterns remain nonbinary.

## Exact replay

```js
function replay(){
 const ps=[2,3,5,7],L=36,H=40,k=4;
 let g=[2];for(const p of ps.slice(1)){const h=[];let x=1,s=0;
   for(let r=0;r<p;r++)for(const v of g){x=(x+v)%p;s+=v;if(x){h.push(s);s=0}}g=h}
 const W=g.length,O=100,G=i=>g[(i%W+W)%W];
 const R=[Int16Array.from({length:W+2*O},(_,i)=>G(i-O))];
 for(let t=1;t<=H;t++){const a=R.at(-1);R.push(a.map((x,i)=>Math.abs(x-a[i+1])))}
 const A=new Int16Array(100),T=new Int16Array(100);
 let count=0;
 for(let d=1;d<=L+1;d++)for(let e=1;d+e<=L+2;e++)for(let f=1;d+e+f<=L+3;f++){
   const m=d+e+f-3,end=d+e+f+2;
   for(let j=0;j<W;j++){let u=A,v=T,h=0,s=0,i=O+j;count++;
     for(let z=0;z<end;z++){s+=G(j+z);if(z!==0&&z!==d&&z!==d+e&&z!==d+e+f){u[h++]=s;s=0}}
     for(let t=0;t<H;t++){const r=R[t];
       v[0]=Math.abs(r[i-t-1]-u[0]);
       for(let z=1;z<h;z++)v[z]=Math.abs(u[z]-u[z-1]);
       v[h]=Math.abs(u[h-1]-r[i+end]);h++;[u,v]=[v,u];
     }
     for(let z=m;z<=H;z++)if(u[z]>2)throw Error("late cell");
   }
 }
 let span=0;for(let i=0;i<W;i++)span=Math.max(span,Array.from({length:H+k+1},(_,j)=>G(i+j)).reduce((a,b)=>a+b,0));
 const N=ps.slice();let n=1,j=0;while(n<=7)n+=G(j++);
 for(let t=0;t<H+2;t++){N.push(n);n+=G(j++)}
 const distinct=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 let a=distinct(N);for(let t=0;t<H;t++){if(a[0]!==1)throw Error("leading");a=distinct(a)}
 const S=[27,28,29,36],J=Array.from({length:45},(_,i)=>20+i).filter(i=>!S.includes(i));
 let b=J.slice(1).map((y,i)=>{let s=0;for(let j=J[i];j<y;j++)s+=G(j);return s});
 const raw=b.length;
 while(b.length>1)b=distinct(b);
 const check=[count,span,N.at(-1),a,raw,b[0]];
 if(JSON.stringify(check)!=="[438672,202,187,[1,2,2,0,0],40,4]")throw Error(JSON.stringify(check));
}
replay();
```
