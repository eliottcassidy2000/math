# A forced odd-run compiler finds a sharp twelve-even inverse budget

In the [depth-64 triple-free census](https://github.com/eliottcassidy2000/math/blob/31f0c7a1e622ac0aad8ee7dc57ea827eebe99984/research/collatz-no-111-depth-64-four-local-joins-and-root-residue-barrier.md), four short rewrites closed 29,411 of 74,130 slope-safe dyadic words. Keep the remaining 44,719, and look only at their **even-incoming** landings, so a fresh inverse arm must start odd. The [single-even cutoff](https://github.com/eliottcassidy2000/math/blob/dd367d36645005b9c8192496a6aecc803fb81e86/research/collatz-one-even-inverse-last-cooling-density-and-no-triple-barrier.md) can be extended without any total inverse-length ceiling:

* No arm using at most **eleven even inverses** gives an eventual smaller source, on any ternary phase of any remaining dyadic word.
* Allow a twelfth even inverse and **eight entire dyadic cylinders** have a smaller fresh source. All eight shortest certificates at that even budget work at the least positive lift, then for every larger lift. Seven certificates have length 34 and one has length 35. They land at steps 58, 61, and 64. All eight named sources are 7 mod 8 and therefore nonsquare on their entire cylinders.
* The other 44,711 words still have no such later certificate with the twelve-even budget, even on a conditional ternary subclass. This does not test odd-incoming landings, root-only receipts, finite smaller-source exceptions from a strictly larger slope, or the full Collatz problem.

One concrete receipt: 3,971,503,002,895,777,787 reaches 6,979,978,643,517,462,161 at step 61; the smaller 3,821,257,838,226,483,879 reaches the same vertex via the reverse word `1010010110110110110110110110110111` read backward from the meeting.

## Why choosing only the lengths of even packets is enough

Work in the shifted height U=height+1. Keep U=(A n+W)/2^i for the same marked seed n. An odd inverse takes U to 2U/3; a packet of h≥1 even inverses takes it to 2^h U−(2^h−1). Every packet must be preceded by a positive odd run; a reverse path ending in an even inverse can have those terminal even inverses removed to make its source smaller.

Write τ=v₃(A). If v₃(W)=v<τ, the valuation of U is exactly v for every seed in the cylinder. For an odd run of length j followed by an even packet h to allow a **further** odd inverse, the two terms after the even packet must have matching valuations. Thus necessarily
```
j = v − v₃(2^h−1).
```
There is nothing to enumerate if j≤0. The actual divisibility and later slope remain checked after the update. A terminal pure-odd run can use any length up to v and one tests the shortest length giving a smaller slope (or an equal slope and smaller intercept).

If v₃(W)≥τ, the normalized coefficient is a unit mod 3, so a terminal odd chain of arbitrarily selected length is available on a single marked ternary residue class. Taking a sufficiently long one forces a smaller slope. That immediately supplies an existential certificate at the current even budget: no further packet is necessary for the question of whether any eventual smaller rival exists. Until that point, the recursion branches over **compositions of the even budget**, not over how many odds go in each gap. The finite search is exhaustive for this scope even though it imposes no total reverse-length bound.

This is a packet-level use of the [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md). The [length-80 linked square exclusion](https://github.com/eliottcassidy2000/math/blob/17690fb5ae1562527182d8e14d3933d58aedf3dc/research/heraclitus_collatz_third_square_join_exclusion_80_whole_initial_ascent.md) uses a different admissible-word bank. The present forced valuation lets us discard odd-run choices on any prescribed even packet budget, but proves no new cutoff for that square-marked ascent.

## Exact replay

Compute each distinct even-incoming prefix once and hand the result to its dyadic extensions. For every reported whole-word witness, replay inverse integrality and strict height against the least positive seed. Its slope is at most one and its forward prefix has no smaller height on any lift. The affine lift coefficient of the rival is divisible by 8, because the reverse length alone contributes at least 34 powers of 2 before subtracting the landing depth from 64; odd denominators do not change this.

```js
const P2=Array.from({length:80},(_,i)=>2n**BigInt(i)),P3=Array.from({length:80},(_,i)=>3n**BigInt(i));
const mod3=x=>Number((x%3n+3n)%3n);
function fwd(H){const out=[];function go(j,r,u,t,run){
 if(j===H){out.push(r);return;}
 for(let e=0;e<2;e++){const s=t+e;if(e&&run===2||P3[s]<P2[j+1])continue;
 const f=Number(u&1n)!==e,a=u+(f?P3[t]:0n);
 go(j+1,r+(f?P2[j]:0n),e?(3n*a+1n)/2n:a/2n,s,e?run+1:0);
 }}go(0,0n,0n,0,0);return out;}
const mod=(x,m)=>(x%m+m)%m;
function inv(x,m){let a=0n,b=1n,u=m,v=x%m;while(v){let q=u/v;[u,v]=[v,u-q*v];[a,b]=[b,a-q*b];}return mod(a,m);}
function runPackets(H,E){
 const words=fwd(H),M=P2[H],cache=new Map(),hist=Array(E+1).fill(0),part=Array(E+1).fill(0),ex={},px={},witnesses=[];let removed=0;
 const v3=x=>{if(!x)return Infinity;let n=0;while(x%3n===0n){n++;x/=3n;}return n;};
 const p3=Array.from({length:250},(_,i)=>3n**BigInt(i)),p2=Array.from({length:250},(_,i)=>2n**BigInt(i));
 for(const r of words){
  let y=r,B=M,w=0,word="",t=0,C=0n,old=false,land=[];
  for(let i=0;i<=H;i++){
   if(i>=3&&((w&7)===4||(w&31)===16)&&2n*B<3n*M)old=true;
   if(i>=7&&(w===204||(w&127)===76)&&16n*B<27n*M)old=true;
   if(i&&!(w&1))land.push([i,t,C,word]);
   if(i===H)break;
   const b=Number(y&1n);w=(2*w+b)&255;word+=b;
   if(b){C=3n*C+P2[i];t++;B=3n*B/2n;y=(3n*y+1n)/2n;}
   else{B/=2n;y/=2n;}
  }
  if(old){removed++;continue;}
  let best=null;
  const better=(a,b)=>a&&(!b||a.e<b.e||a.e===b.e&&a.k<b.k);
  for(const [i,t,C,word] of land){
   if(!cache.has(word)){
    let found=null;
    const V=P2[i];
    function go(A,W,e,k,w){
      if(found&&e>found.e)return;
      const t=v3(A),j=v3(W),fixed=j<t;
      let l=1;while(p2[l]*A>p3[l]*V || (p2[l]*A===p3[l]*V&&W>=A))l++;
      if(!fixed||l<=j){
        const d=Math.max(0,l-t),c=d?mod(-W/p3[t]*inv(A/p3[t],p3[d]),p3[d]):0n;
        const o={i,e,k:k+l,inv:w+"1".repeat(l),d,c:c.toString(),word};
        if(better(o,found))found=o;
        return;
      }
      for(let u=1;e+u<=E;u++){
        const a=j-v3(p2[u]-1n);if(a<=0)continue;
        const b=p2[a+u];go(b*(A/p3[a]),b*(W/p3[a])-(p2[u]-1n)*V,e+u,k+a+u,w+"1".repeat(a)+"0".repeat(u));
      }
    }
    go(P3[t],C+V,0,0,"");
    cache.set(word,found);
   }
   const a=cache.get(word);if(better(a,best))best=a;
  }
  if(best){if(!best.d){ const T=x=>x&1n?(3n*x+1n)/2n:x/2n;let y=r;for(let z=0;z<best.i;z++)y=T(y);let u=y;for(const bit of best.inv){if(bit==="1"){if((2n*u-1n)%3n)throw Error('non-integral');u=(2n*u-1n)/3n;}else u*=2n;}if(u<=0n||u>=r)throw Error('finite carry');witnesses.push({r:r.toString(),y:y.toString(),x:u.toString(),i:best.i,k:best.k,e:best.e,inv:best.inv});}hist[best.e]++;ex[best.e]??={...best,r:r.toString()};if(best.d){part[best.e]++;px[best.e]??={...best,r:r.toString()};}}
 }
 return {H,E,words:words.length,removed,cache:cache.size,hist,part,ex,px,witnesses};
}
const x=runPackets(64,12);
if(x.words!==74130||x.removed!==29411||x.cache!==99019||
   x.hist.slice(0,12).some(Boolean)||x.hist[12]!==8||x.part.some(Boolean)||
   x.witnesses.some(w=>BigInt(w.x)%8n!==7n)||
   x.witnesses.map(w=>w.k).sort().join()!=="34,34,34,34,34,34,34,35")throw Error("census mismatch");
console.log(x.witnesses);
```
