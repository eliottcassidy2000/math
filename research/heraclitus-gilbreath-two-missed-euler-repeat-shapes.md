# Two missed Euler labels: repeat shape determines whether lane checks fail

[Littlewood's one-defect test](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) identifies full coverage from the eight-lane mask when exactly zero or one of the 32 coarse labels is missing. At exactly two missing labels, keep the shape of the repeats: one tripled label versus two doubled labels. These cases give different exact outcomes.

Over free binary tapes the full support is:
```
shape               marked walks    distinct masks   walks in full-tour code
full                   65536              8               65536
one doubled           843776            248                   0
one tripled           283648            248                   0
two doubled          4308480            256              393216
```
In particular even allowing two omissions, the same five voltage checks never accept a tripled label. But with two doubled labels every mask occurs, including every full-tour mask. No linear or nonlinear classifier of the eight bits alone can separate full coverage from two doubled labels. The code in the last column is exactly {0,51,85,102,153,170,204,255}, not merely equality on opposite lanes. In that order the two-doubled multiplicities on the full-tour masks are (53760,45504,51200,45504,45504,51200,45504,55040).

A separate odd-prime sieve to 100,000,000, using all complete consecutive 40-prime windows, gives counts **4,62,48,379** in the four rows. The full-tour code accepts **28** two-doubled windows and no tripled window. Nine of the 28 already match a mask that appears on an actual full tour in this same sample: two at 51, five at 102, and two at 204. In particular this is not only a free-tape overlap. It does not constrain the unrestricted integer Gilbreath wall or guarantee recurring prime windows.

## Replay

Represent the coarse state by bits 1 through 4 and the current edge choice by bit 0. Start at each of the 16 coarse states; every starting state has a physical 8-bit representative, and specifying the 32 choices generates a physical tape. A label already in the visited mask takes one unit from the repeat budget. Track its identity, since the two charges can hit the same label. The lane bit is the XOR of choices at steps congruent to the lane mod 8. The following verifies both tables.

```js
function v(u){
 let z=0;
 for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){
  z^=((u>>((r+j)%8))&1)<<r;
  if(!j)break;
 }
 return z;
}
const V=Uint8Array.from({length:256},(_,u)=>v(u));
const rep=new Map;for(let u=0;u<256;u++)rep.set(V[u],u);
const Nxt=new Uint8Array(32);
for(const [a,u] of rep)for(let e=0;e<2;e++)Nxt[a|e]=V[(u>>1)|(((u&1)^e)<<7)];
const code=[0,51,85,102,153,170,204,255];
const bank=()=>Array.from({length:4},()=>new Uint32Array(256));
const free=bank();
function walk(a,k,seen,d1,d2,w){
 if(k===32){free[d1<0?0:d2<0?1:d1===d2?2:3][w]++;return;}
 for(let e=0;e<2;e++){
  const l=a|e,b=1<<l,repeat=seen&b;
  if(repeat&&d2>=0)continue;
  walk(Nxt[l],k+1,seen|b,repeat&&d1<0?l:d1,repeat&&d1>=0?l:d2,w^(e<<(k%8)));
 }
}
for(const a of rep.keys())walk(a,0,0,-1,-1,0);
const row=A=>A.map(r=>[r.reduce((s,x)=>s+x,0),r.filter(n=>n).length,code.reduce((s,w)=>s+r[w],0)]);
console.log(row(free));
const limit=100000000, composite=new Uint8Array((limit>>1)+1);
for(let p=3;p*p<=limit;p+=2)if(!composite[p>>1])for(let j=p*p;j<=limit;j+=2*p)composite[j>>1]=1;
const prim=bank(), label=new Uint8Array(64), win=new Uint8Array(64), freq=new Int8Array(32);
let u=0,i=-1,d=0;
for(let p=3;p<=limit;p+=2)if(!composite[p>>1]){
 i++;const bit=(p>>1)&1;u=(u>>1)|(bit<<7);if(i>=7)win[(i-7)&63]=u;if(i<8)continue;
 const s=i-8,a=s&63;
 if(s>=32&&!--freq[label[(s-32)&63]])d--;
 const l=V[win[a]]|((win[a]&1)^bit);label[a]=l;if(!freq[l]++)d++;
 if(s<31||d<30)continue;
 prim[d===32?0:d===31?1:freq.includes(3)?2:3][win[(s-31)&63]^u]++;
}
console.log(row(prim));
```

## Matched prime masks can also disagree on integer cooling

[Littlewood's integer check](https://github.com/eliottcassidy2000/math/blob/e78d30a0a427825df9064d0491911a2173f0044c/research/littlewood-gilbreath-near-euler-actual-integer-heat.md) found the one-defect hot examples. Extending it to these two-defect shapes gives zero hot windows among all 48 tripled-label windows, and 23 among the 379 two-doubled windows. Of the 28 two-doubled windows that pass the full Euler mask criteria, 10 never reach a binary half-gap row. “Hot” here means no row is contained in {0,1}, up to and including the apex.

The strongest collision in the sample is checkable by trial division alone. Both following intervals contain exactly 40 consecutive primes and have the **same mask 102**:

- [75,340,541, 75,341,293]: all 32 labels, cools at depth 17, apex 0.
- [48,941,681, 48,942,433]: misses labels 4 and 26, repeats labels 5 and 27; never cools, apex 2. Its last five rows are [0,0,2,0,2], [0,2,2,2], [2,0,0], [2,0], [2].

To add the integer census to the replay, store each prime in a 64-slot ring with index i mod 64. In the counting branch, start is index s−31. Form the 39 integer half-gaps from those 40 ring entries, repeatedly replace a row by the absolute difference of its consecutive entries, and record whether any row has maximum ≤1. Both displayed witnesses were independently replayed via trial division of every odd integer in their short intervals. Since neither starts at prime 2, neither settles the original wall question.
