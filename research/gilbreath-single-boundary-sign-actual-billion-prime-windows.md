# Actual prime windows with one boundary comparison against the orientation

We swept every consecutive odd-prime window whose last prime is at most (10^9), using widths 8, 16 and 32 in the gap row. For each orientation separately require all but one comparisons to be weakly in that orientation; the exception must be strict and at either end of its row. A one-cell row is counted once, under “left.” This is more inclusive than the [midpoint-only billion screen](https://github.com/eliottcassidy2000/math/blob/f4966c5faeae94230c114f80c44b755c82c12101/research/littlewood-gilbreath-midpoint-weak-prime-wheel-and-billion-screen.md), whose absence at row four we independently recover.

There are 50,847,533 odd primes through the cutoff, ending at 999,999,937. At width eight, 2,162 source rows are nondecreasing and 2,042 are nonincreasing (weak). Only **eight** windows have the single-boundary motif, none without ties and none at the midpoint. At widths 16 and 32 there is no monotone source row, even with ties, so the boundary motifs at height at least two cannot occur there.

| Orientation away from the exception | Row | Boundary | Count | First prime of earliest witness |
|---|---:|---|---:|---:|
| Nonincreasing | 7 | Left | 2 | 82248097 |
| Nondecreasing | 2 | Right | 1 | 499258037 |
| Nonincreasing | 6 | Left | 1 | 514960261 |
| Nondecreasing | 7 | Left | 2 | 566259769 |
| Nondecreasing | 2 | Left | 1 | 965339467 |
| Nonincreasing | 2 | Left | 1 | 981123001 |

The penultimate-row exception is realized in **actual** primes:
`514960261, 514960289, 514960307, 514960321, 514960333, 514960343, 514960351, 514960357, 514960361`.
Trial division independently certifies all nine endpoints and all intervening composites. Their eight full gaps are `28, 18, 14, 12, 10, 8, 6, 4`. Comparison in the decreasing orientation fails only at index zero of row six; row six then equals (2,2), and the finite local apex is 0. That is not the apex anchored at the prime 2, and not a Gilbreath counterexample. Nor do the observed widths provide a bound as the cutoff increases.

The sieve is segmented and retains only the last 32 half-gaps; the monotone run counters filter all widths where the exception cannot be on row one. Both signs are tested when a source row is constant. An independent ordinary Eratosthenes replay through (10^8) recovers the 242 increasing and 232 decreasing eight-gap candidates and the one left final-row witness in that prefix. The filtering step never assumes that endpoint admissibility forces consecutiveness. Compare [sign-chamber admissibility](https://github.com/eliottcassidy2000/math/blob/77cd674039774c22c6897db4043cf89304e83a02/research/gilbreath-frozen-sign-chambers-admissible-prime-gap-lift.md) and [the left late sign's prime-wheel height](https://github.com/eliottcassidy2000/math/blob/e11a8e3032db6f34b2543647baa877f3ee68fb0a/research/gilbreath-left-late-sign-admissibility-sharp-leading-peak.md); those results remain separate from actual occurrence.

### Replay (Node)

```js

function scan(X){
 const base=[];for(let p=3;p*p<=X;p+=2)if(base.every(q=>q*q>p||p%q))base.push(p);
 const width=[8,16,32],counts=Object.fromEntries(width.map(w=>[w,{order:[0,0],C:{},at100M:null}]));
 const G=new Int32Array(32),A=new Int32Array(32);let i=0,p0=0,prev=0,up=0,dn=0,n=0,last=0,saved=false;
 function record(q){
  if(q>100000000&&!saved){for(const w of width)counts[w].at100M=JSON.parse(JSON.stringify({n,last,order:counts[w].order,C:counts[w].C}));saved=true}
  n++;last=q;if(!p0){p0=q;return}
  const d=(q-p0)>>1;G[i&31]=d;p0=q;
  up=i===0||d<prev?1:up+1;dn=i===0||d>prev?1:dn+1;
  i++;prev=d;
  for(const w of width)if(up>=w||dn>=w)for(const sig of [1,-1]){
   if((sig===1?up:dn)<w)continue;
   const record=counts[w];record.order[sig===1?0:1]++;
   for(let j=0;j<w;j++)A[j]=G[(i-w+j)&31];
   let h=0,side=0,tie=false,ok=true;
   for(let r=1;r<w&&ok;r++)for(let j=0;j<w-r;j++){
    const z=A[j+1]-A[j];if(sig*z<0){if(h||(j&&j!==w-r-1)){ok=false;break}h=r;side=j?1:0}
    else if(!z)tie=true;A[j]=Math.abs(z);
   }
   if(!ok||!h)continue;
   const key=sig+"/"+h+"/"+side,e=record.C[key]??={weak:0,strict:0},get=()=>{
    const gap=Array.from({length:w},(_,j)=>2*G[(i-w+j)&31]);
    return {p:q-gap.reduce((x,y)=>x+y,0),q,gap,top:A[0]};
   };
   e.weak++;e.firstWeak??=get();if(!tie){e.strict++;e.firstStrict??=get();}
  }
 }
 const L=1<<20,A0=new Uint8Array(L);
 for(let lo=3;lo<=X;lo+=2*L){
  A0.fill(0);const len=Math.min(L,1+((X-lo)>>1)),hi=lo+2*(len-1);
  for(const p of base){
   if(p*p>hi)break;
   let j=Math.max(p*p,lo+(p-lo%p)%p);if((j&1)===0)j+=p;
   for(let a=(j-lo)>>1;a<len;a+=p)A0[a]=1;
  }
  for(let j=0;j<len;j++)if(!A0[j])record(lo+2*j);
 }
 return {X,n,last,counts};
}

const r=scan(1000000000);
const C=r.counts[8].C;
if(r.n!==50847533||r.last!==999999937||
 String(r.counts[8].order)!=="2162,2042"||
 String(r.counts[16].order)!=="0,0"||String(r.counts[32].order)!=="0,0"||
 Object.keys(C).length!==6||C["-1/6/0"].firstWeak.p!==514960261||
 Object.values(C).reduce((n,e)=>n+e.weak,0)!==8||
 Object.values(C).some(e=>e.strict)) throw Error("census");
const A=[514960261,514960289,514960307,514960321,514960333,514960343,514960351,514960357,514960361];
const actual=[];for(let x=A[0];x<=A.at(-1);x++){
  let p=true;for(let d=2;d*d<=x;d++)if(x%d===0){p=false;break;}
  if(p)actual.push(x);
}
if(String(actual)!==String(A))throw Error("trial division");
console.log(r);
```
