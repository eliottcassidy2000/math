# Close the online gap by checking only doomed wheel vertices

[Shannon's eight-prime panel](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) certifies the final 8,388,608-half-gap prefix at sharp row 174. The panel is 3,5,7,11,13,61,809,5897. Online certification is a different question. This note gives its exact outstanding state set and tests some long provisional blocks; **it does not certify all intermediate prefixes**.

## Exact reduction

A vertex at layer j consists of the position p reached after j half-gaps. All paths start at 3 and use only the two-value bands and eight tests. Call a forward-reachable vertex extendible if it can reach the final layer. Whether a path can continue depends on (j,p), not the earlier gaps. Thus for an extendible vertex **every** prefix history extends to a tape covered by the final-prefix theorem, and its row-174 cell ending at j is already certified. This includes all histories at a singleton layer, since the actual tape supplies a continuation from that unique position.

For an intermediate prefix, a nonbinary row-174 cell has a right endpoint j. On the chosen tape its prefix through j reaches a vertex that cannot be extendible. Conversely any nonbinary row-174 cell ending at a reachable, nonextendible vertex is an online counterexample at that very prefix. Hence the online gap is exactly the collection of cells ending at nonextendible vertices, quantified over all histories of each such vertex, on layers long enough to contain row 174. Independently of this late row, the first 174 entries of the leading wall are fixed by the earlier base certificate in Shannon's source.

We can find these vertices one singleton block at a time. Forward-propagate the wheel layer, and at each next singleton mark exactly the states able to reach that singleton by backward propagation. It has at least the actual continuation to the final layer, and all paths to the final layer have to pass it. No right endpoint from the actual tape is supplied. Only the fixture's coarsened bands enter these checks.

## Exact census

Over the panel and all 8,388,608 layers, there are **1,438,254 nonextendible vertices on 1,393,698 layers**, of which 1,438,254 includes the small early layers where no row-174 cell exists yet. These are in 955,087 of the 6,033,219 closed singleton blocks (including unit blocks in the total). The worst block by number of such vertices is [6,565,186,6,565,205], with 34 nonextendible vertices over 18 layers. A separate forward scan bounds the widest live-position layer by five and longest singleton block by 25 gaps.

As a first exact diagonal test, I restarted Shannon's online compiler at seven singleton layers, using its 175-gap collar reconstruction (the caller uses the latest singleton at or before the collar), and ran each for 25 new appends. The longest closed block starts at 5,746,997, has a doomed endpoint at offset 24, and is included. The test retained row 174 at all 175 tested intermediate prefixes, not just when those blocks closed. Only these sampled windows received symbolic diagonal checks. The restart layers and independently generated wheel positions are below; the table reports the maximum symbolic frontier size in each restart.
```
start      start position    max states
32035      376633             3
71390      901529             7
420532     6119887           11
521584     7711019            4
728632     11034731          24
747483     11340523          10
5746997    99733421           8
```

## Reproduction of the outstanding vertex count

The first function uses Shannon's fixture generator. The second part only keeps one singleton block of forward positions; reverse propagation marks its extendible states. Counts refer to states, not to histories or symbolic diagrams.

```js
function countDoomed() {
function fixture(N){const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,lastPrime}}

const N=8388608,Q=[3,5,7,11,13,61,809,5897],{lo,hi}=fixture(N);
const period=3*5*7*11*13*61,mask=new Uint8Array(period).fill(1);
for(const q of Q.slice(0,6))for(let j=0;j<period;j+=q)mask[j]=0;
const allowed=p=>p<=5897?Q.every(q=>p===q||p%q):mask[p%period]&&p%809&&p%5897;

let cur=[3],nxt=[],L=0,layer=[cur.slice()],d=0,nonzero=0,max=0, positions=0,rows=0,weighted=0, closed=0, biggest=[];
for(let j=0;j<N;j++){
 nxt.length=0;
 for(const p of cur){let x=p+2*lo[j],y=p+2*hi[j];if(allowed(x)&&!nxt.includes(x))nxt.push(x);if(y!==x&&allowed(y)&&!nxt.includes(y))nxt.push(y);}
 if(!nxt.length)throw Error(j);
 if(nxt.length===1){
   let live=nxt,tmp=[],nb=0,nr=0;
   if(layer.length>1)for(let h=layer.length-1;h>=1;h--){
     let step=L+h,count=0;tmp.length=0;
     for(const p of layer[h])if(live.includes(p+2*lo[step])||live.includes(p+2*hi[step]))tmp.push(p);else count++;
     if(count){nr++;nb+=count;weighted+=count*h;}
     let u=live;live=tmp;tmp=u===nxt?[]:u;
   }
   d+=nb;rows+=nr;nonzero+=Number(nb>0);if(nb>max){max=nb;biggest.push([L,j+1,nb,nr])}
   L=j+1;layer=[nxt.slice()];closed++;
 }else layer.push(nxt.slice());
 [cur,nxt]=[nxt,cur];
}
return {L,d,rows,nonzero,max,weighted,closed,biggest};
}
const x=countDoomed();
if(x.d!==1438254||x.rows!==1393698||x.nonzero!==955087||x.max!==34||x.L!==8388608)throw Error(JSON.stringify(x));
```

The next certificate is to clear these vertex-ending cells on all surviving prefix histories, or give one that fails. The reduction neither assumes uniform prime-gap bounds nor promotes a finite certificate to Gilbreath's conjecture.
