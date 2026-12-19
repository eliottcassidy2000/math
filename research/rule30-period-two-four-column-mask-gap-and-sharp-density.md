# Four columns force positive masked-neighbor density under an alternating Rule 30 center

Suppose the stationary Rule 30 center alternates 0,1 on a time interval. Sample column +1 only on the center-zero ticks; call the resulting bits a_n. For any interval of alternation, **the five-sample pattern 00000 is impossible**. Two adjacent sampled ones are impossible already with fewer columns. Thus if the center of the public impulse were eventually alternating, the retained right bit would have lower density at least **1/10 of all ticks**. This improves the [logarithmic limitation of the masked deadline and two-column test](https://github.com/eliottcassidy2000/math/blob/403f521c8d24b5f718fd88714f458a49aa63cc6c/research/rule30-masked-neighbor-logarithmic-obstruction-and-period-two-strip.md) under this particular period hypothesis. It does not rule that hypothesis out.

## Exact four-column language

Keep ordered columns +1,+2,+3,+4, and allow arbitrary two boundary values from column +5 over each pair of updates. Pack each four-bit row q with +1 as the least significant bit. For c the center bit and b the fifth-column bit, one half-step is

    f(q,c,b) = (((q<<1)|c) XOR (q OR ((q>>1)|(b<<3)))) AND 15.

From a zero-center row, the next zero-center row is f(f(q,0,b),1,d), where b,d are free. Start from all 16 possible right rows. The possible row subsets, after a nonempty mask prefix, and their next transitions under one further zero-phase read are as follows (subsets are hexadecimal bitsets, bit q names row q).

| Subset | append 0 | append 1 |
|:--|:--|:--|
| 5555 (initial 0) | 1515 | 2282 |
| aaaa (initial 1) | 5515 | — |
| 1515 | 0505 | 2282 |
| 2282 | 5515 | — |
| 5515 | 1515 | 2282 |
| 0505 | 0101 | 2282 |
| 0101 | — | 2282 |

This table follows by iterating the displayed two-step local rule on the 16 rows and unioning only destinations with the specified least significant bit. It accepts every finite binary word with neither 11 nor 00000, and no other word: after a 1 the zero-transition path uses 5515,1515,0505,0101 before it stops; an initial zero instead uses 5555 followed by the same three terminal states. Thus the criterion is complete and the bound is sharp for the four-column test. The center's own updates can always be supplied by the left boundary values 1 XOR m(t), which does not assert that those boundary values arise from the impulse.

The bound remains sharp in a model that also imposes **every even-shift mismatch deadline** [a,2a+h−1] for all sufficiently late a. Mark every fifth zero-phase sample, and additionally mark zero-phase sample 5·2^j+2 for all j≥3. Consecutive ones remain separated, no five consecutive samples vanish, and the extra marks have zero density. For shifts divisible by ten, compare the additional marks on their own time class 4 modulo 10. The next such mark t=10·2^j+4 is at most 2a−1 for late a. If its translate is also an additional mark, h≥t−4, and the next mark 2t−4 lies within the deadline and does not match its translate. For other even shifts, compare the next two baseline marks ten ticks apart. Their translates are not baseline marks and cannot both be extra marks (extra marks in this construction are never ten ticks apart). For late a both probes are before the deadline. By the finite table and finitely branching compactness, all four right-column updates can be realized together on an infinite strip with those marks. This strip has mask density 1/10, and is not an impulse-orbit construction.

## Sharpness without a free fifth column (periodic control)

There also exists a genuine full-plane Rule 30 solution with temporal period 10, spatial period 155, an alternating center, and one retained 1 per ten ticks. This independent control does not satisfy the actual impulse's masked aperiodicity deadline; both its left and right data are periodic. It shows that an alternating column with the limiting local density is not itself impossible in the full rule.

The solution is supplied by a finite graph of adjacent 10-bit temporal columns. For a column u let R(u) be its cyclic shift presenting the next time bit. With left column l, the next (right) column v must satisfy u OR v=R(u) XOR l. This is possible precisely when the desired bits are 1 on the support of u, and the v bits there are free; the other v bits are fixed. The graph has at most 2^20 vertices (l,u). Anchor l=682 (center alternating starting at zero) and require the even-time bits of u to have their only one at time zero. There are 32 possibilities for the odd-time bits. Breadth-first search of return walks finds a unique compatible starting u=139, with shortest return length 155. Temporal rotation covers a marker in any of the other four zero phases. The replay also checks the returned witness directly against the local update at every one of its 1550 spatial-time cells. Minimality is for this 10-tick template, not for arbitrary time periods.

## Replay

```js
function f(q,c,b){return (((q<<1)|c)^(q|((q>>1)|(b<<3))))&15;}
const table={0x5555:[0x1515,0x2282],0xaaaa:[0x5515,0],
 0x1515:[0x0505,0x2282],0x2282:[0x5515,0],0x5515:[0x1515,0x2282],
 0x0505:[0x0101,0x2282],0x0101:[0,0x2282]};
for(const [m,want] of Object.entries(table)){
 const got=[0,0];for(let s=0;s<16;s++)if((m>>s)&1)
 for(let b=0;b<2;b++)for(let d=0;d<2;d++){const v=f(f(s,0,b),1,d);got[v&1]|=1<<v;}
 if(got.join()!==want.join())throw Error(m);
}
const M=1023,c=682,rot=x=>(x>>1)|((x&1)<<9),matches=[];
for(let j=0;j<32;j++){
 let u=1;for(let i=0;i<5;i++)u|=((j>>i)&1)<<(2*i+1);
 const id=(c<<10)|u,seq=new Int32Array(1<<20),pred=new Int32Array(1<<20);
 pred.fill(-1);pred[id]=-2;seq[0]=id;let size=1,done=false;
 for(let i=0;i<size&&!done;i++){
  const st=seq[i],l=st>>10,r=st&M,d=rot(r)^l;if((r&d)!==r)continue;
  for(let s=r;;s=(s-1)&r){
   const z=(r<<10)|(d&~r)|s;
   if(z===id){const p=[];for(let k=st;k>=0;k=pred[k])p.push(k&M);p.reverse();matches.push([u,p]);done=true;break;}
   if(pred[z]===-1){pred[z]=st;seq[size++]=z;}
   if(s===0)break;
  }
 }
}
if(matches.length!==1||matches[0][0]!==139||matches[0][1].length!==155)throw Error("ring census");
const row=matches[0][1],L=row.length;
if(row[L-1]!==682||(row[0]&341)!==1)throw Error("anchor");
for(let i=0;i<L;i++)for(let t=0;t<10;t++){
 const b=(r,s)=>(row[(r+L)%L]>>(s%10))&1;
 if(b(i,t+1)!==(b(i-1,t)^(b(i,t)|b(i+1,t))))throw Error([i,t]);
}
console.log({period:L,updates:L*10});
```
