# Cap eleven: wheel ceiling 178; cap ten lane two is attained on actual primes

The [seven-prime wheel certificate](https://github.com/eliottcassidy2000/math/commit/e0a84bc6d84a9c800b4a9ed42e2905f859cad078) gives cap-eleven lane maxima \((258,23,13)\). Adding 23 reduces the first to **178**, leaving \((178,23,13)\) as the exact eight-prime-wheel maxima. These are unconditional upper bounds for consecutive primes, not claims of occurrence.

There is a separate positive result: **cap-ten lane two attains its unconditional all-height upper bound of six**. The first such start through \(10^8\) is \(59{,}268{,}887\). Its half-gap word \((6,1,8,6,6,1,8,6,6)\) has row values \(2,5,2,5,2,5,2\), hence six transitions in lane two. The [all-prime cap-ten theorem](https://github.com/eliottcassidy2000/math/commit/25f980a309869f9e8f61d2356efd7113bbab5cff) gives the opposite inequality. This uses actual primes, not a Dickson inference.

## Prime certificate and scan

The ten primes are
\[
 59268887,\ 59268899,\ 59268901,\ 59268917,\ 59268929,\ 
 59268941,\ 59268943,\ 59268959,\ 59268971,\ 59268983.
\]
Trial division of every odd site checked the listed primes through their respective square roots. The 39 skipped odd sites have least divisors, in increasing site order,
\[
 83,3,53,5,3,3,5,23,3,13,11,3,17,3,7,5,3,31,3,5,7,3,3,
 5737,193,3,17,5,3,19,3,5,6907,3,283,3,2647,7,3.
\]

An independent segmented sieve and streaming scan for starts through \(10^8\) give these **actual** maxima and first starts:

| cap | actual lane maxima | first starts |
|---:|:---:|:---:|
| 10 | (7,6,6) | (2812169,14736779,59268887) |
| 11 | (8,6,6) | (4046401,14736779,59268887) |
| 12 | (8,7,6) | (4046401,55164437,59268887) |

The sieve extends 10,000 beyond the start cutoff. This suffices to finish all eligible runs, because the cap-12 bounding wheel allows at most \(329+3\) half-gaps, each at most 12.

Extending the same scan through $10^9$ gives (8,6,6), (9,7,6), and (9,7,6) at caps 10, 11, and 12. The first length-eight lane-zero cap-ten start is 159461531, and the first length-nine lane-zero cap-eleven/twelve start is 942156883. The cap-ten lane-two witness at 59268887 remains the only attaining start in this scan. The first cap-eleven lane-one length-seven start is 783875731; at cap twelve the first is still 55164437.

## Eight-prime replay

Keep the uncrossable-segment cuts of the wheel through 17. Each translation by an old period realizes all omitted-residue pairs modulo 19 and 23 by CRT. At a phase node, compute the exact lane vector retaining physical endpoints; this is an upper bound on all its refinements. Prune it if dominated by complete nodes already found. One bitmap implementation of this recurrence used 304 calls for 19 and 690 calls for 23 beyond the initial segment pass; the code below gives the same recurrence directly using the original rolling triple rows. Early actual starts through 19 are covered by [the small-start check](https://github.com/eliottcassidy2000/math/commit/50a3a93e2a311a41599ac74fd0360ece2ec1bc76). The initial pair at 23 is \((0,1)\), out of lane.


```js
const base=[3,5,7,11,13,17],W=base.reduce((a,b)=>a*b,1);
const good=Uint8Array.from({length:W},(_,i)=>+base.every(p=>i%p));
function segments(H){
  const out=[]; let last=-1,start=-1;
  for(let i=0;i<=2*W;i++)if(good[i%W]){
    if(last>=0&&i-last>H){
      if(start>=0&&start<W)out.push([start,last]);
      start=i;
    }
    last=i;
  }
  return out;
}
function dp(H,l,r,exclude=-1,f23=-1){
  const K=H+1,K3=K**3,rows=Array.from({length:K},()=>new Int32Array(K3).fill(-1));
  const best=[0,0,0],D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
  const g=i=>i>=l&&good[i%W]&&i%19!==exclude&&i%23!==f23;
  for(let i=l;i<=r;i++){
    const row=rows[i%K];row.fill(-1);if(!g(i))continue;
    for(let c=1;c<=H;c++)if(g(i-c))
    for(let b=1;b<=H;b++)if(g(i-c-b))
    for(let a=1;a<=H;a++)if(g(i-c-b-a)){
      const y=D(a,b,c),m=y%3,old=rows[(i-c)%K],j=a*K+b;
      let z=0;
      for(let d=1;d<=H;d++){
        const q=old[d*K*K+j];
        if(q>=z){const x=D(d,a,b);if(x!==y&&x%3===m)z=q+1;}
      }
      row[j*K+c]=z;
      best[m]=Math.max(best[m],z);
    }
  }
  return best;
}

const H=11;
const less=(a,b)=>a.every((v,i)=>v<=b[i]), merge=(a,b)=>a.map((v,i)=>Math.max(v,b[i]));
let best=[0,0,0], count=[0,0];
const roots=segments(H).map(([l,r])=>[l,r,dp(H,l,r)]).sort((a,b)=>b[2][0]-a[2][0]);
for(const [l,r,b] of roots){
 if(less(b,best))continue;
 const child=[];
 for(let a=0;a<19;a++){const v=dp(H,l,r,a);count[0]++;if(!less(v,best))child.push([a,v]);}
 child.sort((a,b)=>b[1][0]-a[1][0]);
 for(const [a,v] of child){
  if(less(v,best))continue;
  for(let c=0;c<23;c++){best=merge(best,dp(H,l,r,a,c));count[1]++;}
 }
}
if(best.join()!=="178,23,13")throw Error(best);
console.log({best,count});
```

The independent prime scan is:

```js
function scan(X){
const N=X+10000, B=1<<20, root=Math.floor(Math.sqrt(N)), primes=[];
for(let n=3;n<=root;n+=2)if(!primes.some(p=>p*p<=n&&n%p===0))primes.push(n);
const state=[10,11,12].map(H=>({H,best:[0,0,0],first:[0,0,0],counts:[0,0,0],words:[[],[],[]],prev:-1,len:0,start:0,word:[]}));
let recent=[];
function note(z){if(z.len>0&&z.start<=X){const k=z.prev%3;if(z.len>z.best[k]){z.best[k]=z.len;z.first[k]=z.start;z.counts[k]=0;z.words[k]=z.word.slice();}if(z.len===z.best[k])z.counts[k]++;}}
function take(p){recent.push(p);if(recent.length<4)return;let [w,x,y,z]=recent;recent.shift();let a=(x-w)/2,b=(y-x)/2,c=(z-y)/2,U=Math.abs(Math.abs(a-b)-Math.abs(b-c)),h=Math.max(a,b,c);
for(const o of state){if(h>o.H){note(o);o.prev=-1;o.len=0;continue;}if(o.prev>=0&&o.prev!==U&&U%3===o.prev%3){o.len++;o.word.push(c);}else{note(o);o.len=0;o.start=w;o.word=[a,b,c];}o.prev=U;}}
for(let left=3;left<=N;left+=2*B){let right=Math.min(N,left+2*B-2),sz=1+((right-left)>>1),bad=new Uint8Array(sz);
for(const p of primes){if(p*p>right)break;let a=Math.max(p*p,Math.ceil(left/p)*p);if(a%2===0)a+=p;for(let i=(a-left)>>1;i<sz;i+=p)bad[i]=1;}
for(let i=0;i<sz;i++)if(!bad[i])take(left+2*i);
}
for(const o of state)note(o);
return state.map(({H,best,first,counts,words})=>({H,best,first,counts,words}));
}
console.log(scan(100000000)); // use 1000000000 for the extended scan
```

## Atlas connections

- [First hits with mixed marks](https://github.com/eliottcassidy2000/math/commit/5b99766fc40575aff75e4738d2381b06cdc25d47) keep the first boundary check separate from wheel admissibility. The actual scan respects each run's first transition, not just its selected sites.
- [The Collatz endpoint budget](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) preserves the terminal mark before pruning; here all omissions are tracked at the actual endpoint coordinate.
- [Matched directed cuts](https://github.com/eliottcassidy2000/math/commit/9458aa4bab40418d098a4f7c77747568b119f0f5) distinguish a genuine physical barrier from local feasibility. Base-wheel gaps let us refine the surviving pieces without traversing the enlarged primorial.

Lane-two attainment does not imply anything about the much longer lane-zero candidate.
