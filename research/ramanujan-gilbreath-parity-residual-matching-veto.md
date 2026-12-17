# A parity-residual matching veto for the next Gilbreath edge

**PROVED.** Combining the [path matching veto](https://github.com/eliottcassidy2000/math/blob/f41751c5550fa504ac8882206b58c914b3089701/research/gauss-gilbreath-two-append-matching-veto.md) with the [two-parity balance](https://github.com/eliottcassidy2000/math/blob/21a3973e5f6edc18dba49db894d71b80dee932be/research/ramanujan-gilbreath-last-nonbinary-gate-two-parity-balances.md) gives a strictly stronger test than taking the larger of the two separate bounds. The combined bound is exact for a path relaxation and runs in linear time for all gates of an edge. It does not extend the 1,783 bounded appends in the [layered Pascal drain](https://github.com/eliottcassidy2000/math/blob/7286acafbb3c1719e0b64348988c7e27db098c27/research/hardy-gilbreath-layered-pascal-drain-certificate.md) or establish infinite renewal.

## Match only the unpaid, even part of the integer height

Put z_(j+1)=|z_j−a_j|. The excess at new position i is bounded by a_i−1 minus the sum of the new suffix z_(i+2),…,z_L, because z_i−z_(i+1)≤a_i. Fix one of the two possible parities at position i+2. All later parities p_j follow from p_(j+1)=p_j XOR (a_j mod 2). Write z_j=p_j+2u_j. The triangle inequality a_j≤z_j+z_(j+1) gives
```
u_j + u_(j+1) >= max(0,(a_j−p_j−p_(j+1))/2).
```
The right side is an integer. Add the full parity weight once, then twice the maximum path matching in these residual edge weights. Minimize over the two starting parities. This never weakens either separate test: the baseline includes the parity weight and, on every matching, each edge's residual-plus-endpoint-parity charge is at least its original old-driver weight.

The bound is exact for the relaxation to these adjacent sum inequalities. For residual edge weights w_j, let M_j be maximum matching weight on the path starting at vertex j. Set u_j=M_j−M_(j+1). These nonnegative labels satisfy each constraint because M_j≥w_j+M_(j+2), and their total is the matching optimum. Actual consecutive folds require more than the sum inequalities.

Equivalently tile the suffix path by single vertices and disjoint pairs, maximizing their total weight. A single weighs p_j; a pair at edge j weighs max(a_j,p_j+p_(j+1)). For a given starting parity, use the larger of the value of the first single plus the optimum starting one vertex later and the first pair plus the optimum starting two vertices later. Maintaining both parity options gives all gate budgets in one backwards scan. If the *old edge is hole-free*, and every a_i is at most one plus its new-suffix budget, this certifies the whole two-append interval. In the [positive-gap variant](https://github.com/eliottcassidy2000/math/blob/8b5faf4858562d20ad35703db96c6c1e394f89f1/research/gilbreath-positive-gap-band-single-prime-deletion.md) the uppermost gate has one additional unit of slack. The old interval must be checked independently if using the combined bound.

## Checked strictness and limitation

The rooted positive half-gap word (1,2,3,4,4,7,5) has passing leading entries and a hole-free final edge (5,2,1,2,0,1,1). At the first gate the separate matching and parity bounds are 3 and 2; the combined bound and true minimum are both 4, enough to protect driver 5. All other gates also pass the combined test. Every first half-gap from 0 through 13 leaves a hole-free new edge. This is a synthetic integer example, not a claim of a prime occurrence. Conversely tail (0,0,2) has combined bound 2 but true passing-orbit minimum 3.

The transfer from [Neményi's original strip drain](https://github.com/eliottcassidy2000/math/blob/0434e1cde329b3ea7e86c83d49e4ed84de4ddb55/05-knowledge/results/nemenyi_gilbreath_data_dependent_pascal_lane_extension_20261212.md) is the separation of binary budget and integer height. The new proof prevents double spending parity when also using integer matches. For a multi-column version, the next test is to combine the exact Pascal parity constraints with residual matches whose forcing drivers are known throughout the strip.

```js
function matching(w){let a=0,b=0;for(let j=w.length-1;j>=0;j--)[a,b]=[Math.max(a,w[j]+b),a];return a}
function cert(s){
 let p=0, cost=[0,0], res=[[],[]], init=true;
 for(const a of s){for(let e=0;e<=1;e++){let v=p^e,w=v^(a&1);cost[e]+=w;
   if(!init)res[e].push(Math.max(0,(a-v-w)/2));
 }init=false;p^=a&1;}
 return [matching(s.slice(1)),Math.min(...cost),Math.min(...cost.map((x,i)=>x+2*matching(res[i])))];
}
function exact(s){const U=1+s.reduce((a,b)=>a+b,0);let w=Infinity;
 for(let y=0;y<=U;y++){let x=y,v=0;for(const a of s){x=Math.abs(x-a);v+=x;}if(x<=1)w=Math.min(w,v);}
 return w;
}

function step(a,x){const b=[x];for(const y of a)b.push(Math.abs(b.at(-1)-y));return b}
function holeFree(a){let r=1;for(let i=a.length-1;i>=0;i--){if(a[i]>r)return false;r+=a[i]}return true}
let a=[];for(const x of [1,2,3,4,4,7,5]){a=step(a,x);if(a.at(-1)>1)throw Error("boundary")}
if(a.join()!=="5,2,1,2,0,1,1"||!holeFree(a)||cert(a.slice(1)).join()!=="3,2,4"||
   exact(a.slice(1))!==4)throw Error("strict witness");
if(!a.every((y,i)=>y<=1+cert(a.slice(i+1))[2]))throw Error("other gates");
for(let x=0;x<=13;x++)if(!holeFree(step(a,x)))throw Error("unexpected new hole");
if(cert([0,0,2])[2]!==2||exact([0,0,2])!==3)throw Error("relaxation gap");
for(let n=0;n<=6;n++)for(let k=0;k<5**n;k++){
 const s=Array.from({length:n},(_,i)=>Math.floor(k/5**i)%5),[m,p,b]=cert(s);
 if(b<Math.max(m,p)||b>exact(s))throw Error("invalid bound");
}
```
