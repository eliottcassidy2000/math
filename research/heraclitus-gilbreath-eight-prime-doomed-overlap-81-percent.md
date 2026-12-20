# Transfer 1,168,802 doomed eight-prime vertices from the nine-test online certificate

[Weil's exact doomed-vertex reduction](https://github.com/eliottcassidy2000/math/blob/200390fcfbe97035d02596226f5fe78ead97cabd/research/weil-gilbreath-eight-prime-panel-online-doomed-vertex-reduction.md) left 1,438,254 reachable vertices for the eight-test panel which cannot continue to the next singleton (and hence are not covered by the [final-prefix proof](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md)). A second certificate already proves the rightmost row-174 cell at **1,168,802** of these vertices, without recomputing any absolute differences. Only **269,428** doomed vertices are now unaccounted for by this overlap test; 24 early vertices have no row-174 cell at all. This is not yet a full online certificate for the optimal eight-prime panel.

The second certificate uses the same eight tests plus 151. This nine-test panel is a subset of the [fully online seven-test plus two arriving bits certificate](https://github.com/eliottcassidy2000/math/blob/ffc491b4196fcd44b8b59ea109d3217eee9e98d1/research/euler-eight-million-online-row174-seven-tests-two-arriving-bits.md): the fixed left endpoints of the two bits are forced by the baseline seven tests, and the rejected position at each marked right cut is divisible by, respectively, 5897 or 809. Both extra divisibility tests are in the nine-test panel. This comparison is valid at every intermediate prefix, including before either bit arrives. It does not assume the optimal eight tests are themselves online.

## Exact suffix transfer

A right-ending row-174 cell at half-gap count j depends only on the 175 inputs between cut layers j−175 and j. Consider any path in the eight-test graph reaching the ending vertex. If **every** position on that cut-layer suffix is reachable in the nine-test graph at its own layer, the suffix is realizable in the nine-test graph. In fact choose any nine-test prefix reaching its first position, then copy the suffix. On every copied edge the band is unchanged and its arrival position satisfies all nine tests, since it is reachable under nine. Conversely a suffix with all its **positions** fixed cannot belong to the nine-test graph if any of those positions is unreachable there. This concerns whole suffixes, not any presumed independence of gaps.

For each eight-test vertex track the minimum and maximum over all reaching histories of the most recent nine-unreachable layer (−1 if none). If the new vertex is nine-unreachable, both values reset to the current layer; otherwise merge incoming histories by minimum and maximum. At a doomed vertex with j≥175 and max<j−175, every local suffix is covered, and the result transfers exactly. If min≥j−175 none transfer by this test; the other cases are mixed.

| Doomed vertices | Count |
|---|---:|
| Before row 174 exists | 24 |
| Every reaching history transfers | 1,168,802 |
| Only some reaching histories transfer | 252,497 |
| No whole positional suffix transfers | 16,931 |

A suffix's *gap sequence* could still transfer after translation if its current absolute positions do not transfer. The last two cases are unresolved by the present test, not claims of a bad cell. First mixed state is (layer 740, position 5651); first none is (1335, 11023). Group backward pruning at the next eight-test singleton gives exactly the same 1,438,254 vertices as Weil's census.

## Replay

The fixture generator is the existing exact prime sieve and exposes only coarse bands to the test. No exact endpoint is used by either forward wheel pass.

```js
function fixture(N){const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,lastPrime}}
function compare(N,fixture){
 const Q=[3,5,7,11,13,61,809,5897],{lo,hi}=fixture(N);
 const period=3*5*7*11*13*61,mask=new Uint8Array(period).fill(1);
 for(const q of Q.slice(0,6))for(let j=0;j<period;j+=q)mask[j]=0;
 const allowed=p=>p<=5897?Q.every(q=>p===q||p%q):mask[p%period]&&p%809&&p%5897;
 const tally={early:0,all:0,mixed:0,none:0,doomed:0,layers:0,blocks:0,byEpoch:{},first:{}};
 let X=[[3,-1,-1]],Z=[3],layers=[X],start=0;
 for(let j=0;j<N;j++){
   const Y=[],good=[];
   for(const p of Z){
      const x=p+2*lo[j],y=p+2*hi[j];
      if(allowed(x)&&(x===151||x%151)&&!good.includes(x))good.push(x);
      if(y!==x&&allowed(y)&&(y===151||y%151)&&!good.includes(y))good.push(y);
   }
   for(const [p,min,max] of X){
     const x=p+2*lo[j],y=p+2*hi[j];
     for(const q of x===y?[x]:[x,y])if(allowed(q)){
       const z=Y.find(s=>s[0]===q),a=good.includes(q)?min:j+1,b=good.includes(q)?max:j+1;
       if(z){z[1]=Math.min(z[1],a);z[2]=Math.max(z[2],b);}else Y.push([q,a,b]);
     }
   }
   if(!Y.length||!good.length)throw Error("empty");
   if(Y.length===1){
     let live=[Y[0][0]],nr=0;
     for(let i=layers.length-1;i>=1;i--){
       const h=start+i,next=[];let saw=false;
       for(const [p,min,max] of layers[i]){
        if(live.includes(p+2*lo[h])||live.includes(p+2*hi[h]))next.push(p);
        else{const k=h<175?"early":max<h-175?"all":min>=h-175?"none":"mixed";tally[k]++;tally.doomed++;if(!(k in tally.first))tally.first[k]=[h,p,min,max];let e=h>>20;tally.byEpoch[e]??=[0,0,0,0];tally.byEpoch[e][["early","all","mixed","none"].indexOf(k)]++;saw=true;}
       }
       nr+=Number(saw);live=next;
     }
     tally.layers+=nr;tally.blocks+=Number(nr>0);
     start=j+1;layers=[Y];
   }else layers.push(Y);
   X=Y;Z=good;
 }
 return {...tally,start,end:X};
}
const T=compare(8388608,fixture);
if([T.early,T.all,T.mixed,T.none,T.doomed,T.layers,T.blocks].join()!==
   "24,1168802,252497,16931,1438254,1393698,955087")throw Error(JSON.stringify(T));
```

The reduction does not address the unbounded Gilbreath conjecture.

## Subsequent closure

[Erdős’s independent zero-delay replay](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) has now checked every eight-test prefix through the same finite endpoint, including all histories in the 269,428 vertices that our overlap test could not cover. The overlap census remains an exact decomposition and independent shortcut, but its remainder is no longer an unresolved finite target.
