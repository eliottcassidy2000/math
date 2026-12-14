# The fibers and erasure cost of a saturated Pascal read

[Hadamard's 35-lane certificate](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) answers how many reads this calibrated prime prefix needs. [Euler's meet-closure criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md) independently obtains the equality criterion. Here are its exact fibers, all minimum completions, and a strict redundancy bound.

## Fibers and optimal proofs

In a bit-submask cube, the Pascal transform over F₂ is its own inverse. Write b_q = XOR of all y_x at x⊆q, and read b on a set Q. If Q is meet-closed, every x lying under some q in Q has a least such q, its closure. The others are free. Put F_q={x: closure(x)=q} and r_q=XOR of y on F_q. Then b on Q is Z_Q r, where Z_Q is the unit triangular zeta matrix of Q in an inclusion-respecting order. Thus the minimum number of paid outputs consistent with **any** observed b is wt(r), not only when this minimum equals |Q|. All minimizers choose one site in every odd fiber, none in other fibers, and zero on free coordinates. Their number is the product of the sizes of the odd fibers.

For completeness, saturation has no other mechanism. The columns on Q form a basis for the system. If their solution uses fewer than |Q| sites we are done. If it uses all, any column of coordinate weight at least two can replace its basis summands and lower the cost. A covered x is a single basis column exactly when its upper read set has a least element. Applying this to x=q∩q' proves necessity of meet closure. Conversely with meet closure all columns are a single basis column or zero; saturation holds exactly when all fibers are odd.

## Losing one raw lane

For a meet-closed Q, erase q. The missing read can take either value, so the exact new guarantee is min(wt(r), wt(r+Z_Q⁻¹ e_q)). At saturation this is |Q| minus the weight of the q-th column of the inverse. This gives a complete erasure profile from a single triangular solve per lane.

At the actual prime 84,047, the 35 lanes partition all 512 outputs into fibers of size 4 (16 fibers), 8 (4), 16 (3), 24 (2), and 32 (10). All are odd, although the actual output weight is 273. There are exactly 4^16·8^4·16^3·24^2·32^10 = 46730671726813448656774466962980864 minimum completions. Losing lane 511 costs just one of the 35 guaranteed payments. Losing lane 40 or 248 costs 16, dropping the guarantee to 19.

## One extra lane can never insure a saturated target

For any k≥3, there is no k-lane read whose transcript guarantees k−1 outputs after **every** one-lane erasure. Every k−1 subfamily would have to achieve saturation and hence be meet-closed. Two incomparable reads would violate that condition when their meet is erased if it is present, or when any third read is erased if it is not. So the whole read family is a strict chain. Erasing the largest read leaves the first k−1 original fibers, forcing all their parities odd. Erasing the smallest then merges the first two fibers; their XOR is zero, a contradiction.

Therefore the target 35 needs at least **37 distinct lanes** to tolerate the post-read erasure of any one lane, i.e. 592 raw label bits in the same disjoint 16-bit free-input model. This is a lower bound, not a claim that 37 succeeds or a result about external prime promises or adaptive rereads. All of these statements concern the late parity budget, not a global Gilbreath proof.

## Exact replay

First the actual consecutive-prime prefix and its fiber and erasure census, then the general criterion and erasure obstruction checked on every transcript through three address bits (6,654 transcripts, 6,480 with k≥3).

```js
{

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const S=40,T=208,Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511], need=35;
const A=Q.slice().sort((a,b)=>a-b),counts=new Map(A.map(q=>[q,0])),par=new Map(A.map(q=>[q,0]));for(let x=0;x<L;x++){const c=A.filter(q=>(q&x)===x);if(c.length){const j=c.reduce((a,b)=>a&b);if(!counts.has(j))throw Error([x,j]);counts.set(j,counts.get(j)+1);par.set(j,par.get(j)^row[x]);}}let hist={},prod=1n,drop={};for(const z of counts.values()){hist[z]=(hist[z]??0)+1;prod*=BigInt(z);}for(const q of A){let d=new Map(),w=0;for(const r of A){let e=+(q===r);for(const [x,b] of d)if((x&r)===x)e^=b;d.set(r,e);w+=e;}drop[q]=w;}console.log({hist,allOdd:[...par.values()].every(x=>x),free:L-[...counts.values()].reduce((a,b)=>a+b,0),weight:row.reduce((a,b)=>a+b,0),prod:String(prod),drop});
}
{
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
let checks=0,erasure=0;
for(let d=0;d<=3;d++){
 const n=1<<d,z=Array.from({length:1<<n},(_,x)=>{let y=0;for(let q=0;q<n;q++)y|=(pc(x&Array.from({length:n},(_,t)=>(t&q)===t?1<<t:0).reduce((a,b)=>a|b,0))%2)<<q;return y;});
 for(let mask=0;mask<1<<n;mask++){
  const J=Array.from({length:n},(_,j)=>j).filter(j=>mask>>j&1),km=J.length;
  const meet=J.every(a=>J.every(b=>mask>>(a&b)&1)),mins=new Map();
  for(let x=0;x<1<<n;x++){const c=z[x]&mask,w=pc(x);mins.set(c,Math.min(mins.get(c)??n,w));}
  for(const [c,w] of mins){
   const fiber=new Map(J.map(j=>[j,0])),x=z.indexOf(c);
   for(let t=0;t<n;t++)if(x>>t&1){const v=J.filter(j=>(j&t)===t);if(v.length){const j=v.reduce((a,b)=>a&b);fiber.set(j,(fiber.get(j)??0)^1);}}
   if((w===km)!==(meet&&J.every(j=>fiber.get(j))))throw Error([d,mask,c,w]);
   if(km>=3){
    const robust=J.every(j=>Math.min(mins.get(c),mins.get(c^(1<<j)))>=km-1);
    if(robust)throw Error("one-erasure exception");
    erasure++;
   }checks++;
  }
 }
}
console.log({checks,erasure});
}
```
