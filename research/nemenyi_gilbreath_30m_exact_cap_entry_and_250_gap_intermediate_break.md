# Exact Gilbreath cap entry through thirty million primes

The fixed-depth caps are genuinely prefix-dependent. A segmented sieve and exact packed folds through prime 30,000,000 (573259391) give:

| Prefix length | First cap 8 | First cap 6 | First cap 4 |
| ---: | ---: | ---: | ---: |
| 15,000,000 | 229 | 230 | 235 |
| 20,000,000 | 229 | 230 | 235 |
| 25,000,000 | 240 | 241 | 245 |
| 30,000,000 | 240 | 241 | 245 |

Units are the original prime gaps; depth 0 is the prime row. This extends the [previous full-prefix replay to 15 million](https://github.com/eliottcassidy2000/each-problem/blob/bef19b06b037dcb8557b59915c38b56eb475a64d/gilbreath/packed-wall-fifteen-million-primes-cap-frontier.md). The first-offender data are scanned from depth 225; every cap already fails at depth 225 on every listed prefix, so by persistence it could not have held at an earlier depth. The leading entry is exactly 1 at every checked depth through 245, when the first off-wall entry is 2. At that point the divided off-wall tape is in {0,1,2} with first entry 1. Any cone containing a 1 has apex at most 1: if both parents contain an odd seed, induct; if precisely one does, the odd seed is its exposed endpoint, so its Pascal parity is odd and its parent height is 1, while the sibling is either 0 or 2. Thus all later leading entries stay 1 **on this finite prefix**. This is a cap-profile calculation, not a record-length verification of the base conjecture or a bound on infinite prime windows.

## The other donor: cap 8 and cap 6 expire before cap 4

The first counterexample to the depth-229 cap 8 and to the depth-230 cap 6 ends at **387100793** (rank 20,684,557). Both heights are **10**. The two starts are respectively 387096091 and 387096079. Each larger-parent path selects the gap (387096133,387096383) of size **250** and pays 240. At depth 231 the same right endpoint still gives 8, and the first cap-six offender is still there.

The depth-235 cap 4 first expires later, at **436277819** (rank 23,163,519). The [independent scalar local replay](https://github.com/eliottcassidy2000/math/blob/8a65541154fee05f1513e45b0fab8deecec05b8a/research/nemenyi_gilbreath_282_gap_expires_depth_235_and_exact_endpoint_cut.md) gives height 6 from the size-282 donor. That window is now proved first within the full scan, not merely a witness. The final hot end at depth 244 has rank 23,163,539 and height 6; at depth 245 the full thirty-million-prime prefix is cold. The reports at depths 229 and 230 thus need a different donor from the reports at 235 and 244.

## Replay

Store divided half-gaps in two 16-bit lanes of a word. The maximum initial half-gap here is 141, so the four 7-bit lanes used in the 15-million run would not be valid. With H=0x80008000, adding the per-lane high bit before subtraction prevents borrow between lanes. XOR with H restores the signed local differences. The sign bits, shifted and multiplied by 65535, make a lane mask that complements exactly the negative lanes. Adding back their unit bits gives exact magnitudes with no interlane carry. The row update consumes its own word and the next unmodified word; only live lanes are inspected.

```js
function run(N=30000000,limit=580000000,d0=225,d1=340){
 const sq=Math.floor(Math.sqrt(limit)),small=new Uint8Array(sq+1),base=[];
 for(let p=3;p<=sq;p+=2)if(!small[p]){base.push(p);for(let j=p*p;j<=sq;j+=2*p)small[j]=1;}
 const a=new Uint16Array(2*(Math.ceil((N-2)/2)+1)),W=new Uint32Array(a.buffer);
 if(new Uint32Array(Uint8Array.of(1,0,0,0).buffer)[0]!==1)throw Error("endian");
 let n=2,last=3,max=0;
 const half=1<<19, buf=new Uint8Array(half);
 outer:for(let L=3;L<=limit;L+=2*half){
  const R=Math.min(L+2*(half-1),limit);buf.fill(0);
  for(const p of base){if(p*p>R)break;let j=Math.max(p*p,Math.ceil(L/p)*p);if(j%2===0)j+=p;for(let z=(j-L)/2;z<half;z+=p)buf[z]=1;}
  for(let x=Math.max(L,5);x<=R;x+=2)if(!buf[(x-L)>>1]){
   let v=(x-last)>>1;if(v>32767)throw Error("need wider lanes "+x);if(v>max)max=v;
   a[n-2]=v;last=x;if(++n===N)break outer;
  }
 }
 if(n!==N)throw Error("limit "+n);
 let h=1,L=N-2,rows=[];
 let bands=[15000000,20000000,25000000,N],first={};
 for(let d=1;d<=d1;d++){
  if(h!==1)throw Error("wall "+d+" "+h);
  if(d>=d0){
   let b=[null,null,null],values=[0,0,0];
   for(let i=0;i<L;i++){const x=a[i];
    if(x>2&&b[0]===null){b[0]=i+d+2;values[0]=2*x;} if(x>3&&b[1]===null){b[1]=i+d+2;values[1]=2*x;} if(x>4){b[2]=i+d+2;values[2]=2*x;}
    if(b[2]!==null)break;
   }
   rows.push([d,b,values]);
   for(const s of bands)for(let z=0;z<3;z++)if((b[z]===null||b[z]>s)&&!first[s+":"+(4+2*z)])first[s+":"+(4+2*z)]=d;
   if(d>=235&&b[0]===null)break;
  }
  h=Math.abs(h-2*a[0]);
  for(let j=0,k=Math.ceil((L-1)/2);j<k;j++){const x=W[j],y=(x>>>16)|(W[j+1]<<16),s=((x|0x80008000)-y)^0x80008000,neg=(s&0x80008000)>>>15;W[j]=(s^Math.imul(65535,neg))+neg;}
  L--;
 }
 return {N,last,max,first,rows};
}
const a=run();
if(a.last!==573259391||a.max!==141)throw Error("prime tape");
const g=d=>a.rows.find(x=>x[0]===d);
if(g(225)[1][2]!==10655495||g(229)[1][2]!==20684557||
   g(230)[1][1]!==20684557||g(235)[1][0]!==23163519||
   g(244)[1][0]!==23163539||g(245)[1].some(x=>x!==null))throw Error("frontier");
console.log(JSON.stringify(a,null,2));
```

Cheap independent checks: trial-divide every odd label from 387096001 to 387100793, and fold the windows with the two specified starts. For the wall marker at depth 245 it suffices to trial-divide and fold only the first 247 primes; the leftmost two entries are 1 and 2. The reported rank-to-label correspondences were additionally checked by prime counting.
