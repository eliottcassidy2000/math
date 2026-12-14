# Lazy adaptive checkpoint: reconstruct only the binary drivers actually needed

[Euler's adaptive checkpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/c3475de6f182b13b7d11906df010a37cb4ddd8e5/cards/marked-ray-escape/gilbreath-adaptive-checkpoint-32-million.md) counts the logical stopping depths but updates a fixed 256-deep strip. A moving cache realizes the logical count as actual integral folds. It never computes an old untraced magnitude; on the certified binary tail, parity *is* the entire height.

## The transfer rule and its exact information price

Let the preceding prime endpoint be p_i, and use half-gaps in the even part. Put q_s=floor(p_(i−s)/2) mod 2. The old driver at depth j has parity

    a_j mod 2 = XOR_(s submask of j+1) q_s.

The half-gap parity is the XOR of its two odd prime-label bits. Absolute difference becomes subtraction modulo two, so iterating j more times gives the displayed Newton coefficient. For a binary old driver its value is therefore exactly the right side, not just a congruence.

Cache the **entire trace actually made in the preceding update**, and its binary-tail cutoff C. To launch the next gap, use cached exact heights wherever available. If the trace goes farther than that, the old driver lies in the already certified binary tail; compute only this driver's Pascal parity. Stop on the first new binary height at depth at least C, before the old odd wall. The new cutoff is one past the last nonbinary value in the executed trace, or zero if none. All subsequent even differences are binary by induction; the odd wall fold then gives one. The argument makes no assumption about what the next actual gap will be.

There is a sharper data count than simply summing Pascal support sizes. If the old trace stores L driver values at depths 0,…,L−1 and the old endpoint bit q_0 is known, those parities determine q_1,…,q_L by a unit triangular solve: the coefficient for depth j includes q_(j+1), and all the other indices are smaller. If the new trace needs a contiguous extension of k old binary drivers, it uses precisely k additional raw prime-label addresses, q_(L+1),…,q_(L+k), with at most one fresh address per extended driver once recent bits are retained. This is optimal for recovering that entire extension when the missing bits are unrestricted and only raw label bits may be queried: the extension determines each of those k unknown bits by subtracting previously available terms. This lower bound prices the formal observer, not an information-theoretic property of the arithmetic primes. Cached XORs still cost arithmetic; fresh-address count is not the total count of parity summands.

The same recent-label cache is valid on the next update, because the new endpoint shifts the available labels one address inward and the executed trace identifies precisely how many labels must survive. A stream may keep a history of raw labels for later extensions; there is no claim that an unknown future stopping depth is bounded by a fixed-memory window.

## Executed true-prime replay

Startup is prime 38,873. Through 31,999,939 the lazy loop executes exactly the 39,306,910 integral folds of Euler's certificate, rather than updating a fixed strip on each launch. It extends 1,230,816 old driver values from parity; direct submask enumeration uses 10,343,572 parity summands, of which at most 1,230,816 are fresh old addresses relative to the held trace.

Through **63,999,979**, it certifies **3,780,990 consecutive successors**, using 78,528,645 actual integral folds, 2,406,431 old binary-driver recoveries, and 20,657,468 parity summands in the direct implementation. The maximum stopping depth is still 161, first at 17,051,981. None of these loops reads a new odd wall height, and there is no preselected checkpoint depth. The prime sieve supplies the true consecutive gaps. This is finite; it does not exclude an actual launch requiring the full even edge.

Archive transfers: [the Golay/Hamming block construction archive](https://github.com/eliottcassidy2000/math/blob/52900edf798a83f10987e0b5393d6213c379481b/04-computation/golay_dynkin_chain.py) suggested completing a known binary fiber through a linear read; [the metagraph source–sink recursion](https://github.com/eliottcassidy2000/math/blob/7a03dac6e09519198d0790aad322ece2d67cbc71/04-computation/Gn_recursive_structure_s171.py) suggested caching the smaller exact interior while computing only newly needed boundary data; [the Cayley/rapidity triple script](https://github.com/eliottcassidy2000/math/blob/83abc11ca2776d2b77a125ff28c6454bea624a84/04-computation/whimsical_triples_s90bb.py) suggested keeping the exact and transformed descriptions in their own coordinates. The useful formal pattern for other tracks is exact marked height until the model identifies a residue with the entire remaining state. No absolute shtuka or Chan–Pak theorem follows.

```js
function go(lim){
 const s=new Uint8Array(lim+1),p=[];
 for(let j=2;j<=lim;j++)if(!s[j]){p.push(j);for(let q=j*j;q<=lim;q+=j)s[q]=1;}
 const start=p.indexOf(38873),par=Uint8Array.from(p,x=>(x>>1)&1);
 let old=[1];for(let k=2;k<=start;k++){let r=[p[k]-p[k-1]];for(let q of old)r.push(Math.abs(r.at(-1)-q));old=r;}
 if(old.pop()!==1)throw Error("initial wall");
 let C=old.findLastIndex(a=>a>2)+1;old=old.slice(0,C+1).map(z=>z/2);
 let folds=0,queries=0,reads=0,maximum=0,where=0,largestQuery=0,deep=0,ratio=0;
 for(let k=start+1;k<p.length;k++){
  let u=(p[k]-p[k-1])/2,t=0,X=[u],lastHot=(u>1?0:-1);
  let extra=0;
  while(t<C||u>1){
   if(t>=k-2)throw Error("wall not inferred from shallow interior");
   let a;
   if(t<old.length)a=old[t];
   else{
    const m=t+1;let v=0,n=0,j=m;do{v^=par[k-1-j];n++;if(!j)break;j=(j-1)&m;}while(true);
    a=v;queries++;reads+=n;extra+=n;largestQuery=Math.max(largestQuery,n);
   }
   u=Math.abs(u-a);X.push(u);t++;
   if(u>1)lastHot=t;
  }
  folds+=t;if(extra>0)deep++;ratio=Math.max(ratio,extra);C=lastHot+1;old=X;
  if(t>maximum){maximum=t;where=p[k];}
 }
 return {last:p.at(-1),checked:p.length-1-start,folds,queries,reads,maximum,where,largestQuery,deep,ratio};
}
const x=go(64000000);if(x.checked!==3780990||x.last!==63999979||x.folds!==78528645||x.queries!==2406431||x.reads!==20657468||x.maximum!==161||x.where!==17051981)throw Error('replay'); console.log(x);
```
