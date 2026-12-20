# At 26 lanes, a seven-row makes the nine-row port graph triangle-free of degree at most two

In the five-erasure model, there are nine independent named binary rows. Outside each named support the other eight rows span a distance-six code. Assume length 26 and at least one weight-nine row R. Study the graph on the weight-nine names, putting an edge when they meet in exactly one site. Then:

- If there is **no coordinate equal to full codeword parity**, this graph is triangle-free and has maximum degree four.
- If any named row weighs seven, there is no parity coordinate and maximum degree drops to **two**.
- If two or more named rows weigh seven, the graph is a **matching**.

These are necessary conditions, not a 26-lane exclusion. [Gauss's concurrent named search](https://github.com/eliottcassidy2000/math/blob/68cdeac5541107e97ff8d266d5a46ad871a2598a/research/gauss-elliptic-five-erasure-only-all-eight-at-26.md) excludes the nine-row profiles by a different finite route; the value here is the explicit overlap-graph constraint before completing that search. The starting point is the [unique length-17 even QR residual](https://github.com/eliottcassidy2000/abstract-structures/blob/2a7d5071b062648b57957badcf37360c40e7ecde/abstract-concepts/elliptic-five-erasure-25-parity-gram-obstruction.md) and the [quadratic gluing obstruction](https://github.com/eliottcassidy2000/math/blob/c843d93680bc99cd0b22a81a1bb5df2a789cb567/research/cauchy-elliptic-five-erasure-26-quadratic-gluing-obstruction.md).

## The tight selectors determine a single nonzero form

Outside R the code is the even extension D of shortened QR. Each selector v has exactly one even lift x_v: the two lifts differ by the odd word R. The lift is linear. Let g_j(v) be its bit at inside site j. A weight-nine neighbor T meeting R only at j has outside mask D[t] of weight eight. For each v with two outside bits off D[t], the remaining eight inside sites must have exactly four ones, since both lifts must reach distance six outside T. Thus g_j(v)=0, because the outside and full lift are even. Also g_j(t)=0 since x_t=T+R.

For every one of the 85 weight-eight selectors t the tight selectors together with t have rank seven. Thus g_j is zero or one specific nonzero form L_t. The 85 forms L_t are distinct. If g_j is zero, the original coordinate j is exactly full codeword parity, since adding R flips both. If there is no parity coordinate, the neighbors of R must therefore use distinct ports. For neighbors t,u using different ports, L_t(u)=L_u(t)=1: the even lift of the other neighbor is its sum with R and includes the first port. Under these two tests the residual intersections have size three or five, never one. Since inside the two neighbors are disjoint, five is too large, so they meet in three. This proves triangle-freeness. Their selectors form a clique in the exact 85-vertex, 24-regular graph defined by the two evaluations and outside intersection three. The clique census by size 0 through 4 is 1,85,1020,2040,408, and none of size five exists.

## How a seven-row removes ports

A global parity coordinate is impossible if at least one named row has weight seven. To see this, delete that coordinate. If a,b,d are the numbers of weight-seven, weight-eight and weight-nine names (no weight six by the linked quadratic note), the nine rows on the remaining 25 sites have weights six for the a sevens and eight for all others. Their total incidence is 72−2a. With binom(x,2)≥2x−3 the total pair incidence is at least 69−4a. It is at most 2 binom(9−a,2)+ab: sevens are now disjoint from all original odd names, and each meets an eight at most once. The upper minus lower bound is at most 3−4a, strictly negative when a>0.

Now let S be any seven-row. By the even QR residual off R, S meets R in exactly one port and has outside weight six. It meets every weight-nine neighbor of R in exactly one site by the same parity rule. It cannot use any occupied single port of the neighbors: the outside support of S would then be disjoint from the neighbor's eight outside sites, making their XOR weigh fourteen, above the QR residual maximum twelve. Thus its selector v must satisfy L_t(v)=1 and intersect D[t] in exactly one for each such neighbor t. The exact census gives eight possible v for one neighbor, and at most one for a compatible pair (476 out of 1020 pairs have it). No compatible triple admits any v. This gives degree at most two if a≥1, and at most one if a≥2 because distinct names must have different selectors outside R.

## Replay
~~~js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const D=[0];for(let j=0;j<8;j++)D.push(...D.map(x=>x^(313<<j)^(1<<16)));
const B=[], forms=new Set(); const rt={};
if(Math.max(...D.map(pc))!==12)throw Error("max");
for(let t=1;t<256;t++)if(pc(D[t])===8){
 const Q=[t];
 for(let v=1;v<256;v++)if(v<(v^t)&&pc(D[v]&~D[t])===2)Q.push(v);
 const L=Array.from({length:255},(_,i)=>i+1).filter(l=>Q.every(v=>!(pc(l&v)&1)));
 if(L.length!==1||forms.has(L[0]))throw Error("form");
 forms.add(L[0]); B.push({t,l:L[0]});rt[Q.length-1]=(rt[Q.length-1]??0)+1;
}
const G=B.map(({t,l},i)=>B.flatMap((z,j)=>{
 if(j<=i||!(pc(l&z.t)%2)||!(pc(z.l&t)%2))return [];
 const d=pc(D[t]&D[z.t]);if(d!==3&&d!==5)throw Error("overlap");
 return d===3?[j]:[];
}));
const F=B.map(({t,l})=>D.flatMap((x,v)=>pc(x)===6&&pc(x&D[t])===1&&pc(l&v)%2?[v]:[]));
const h={},n=[];
function go(S,C,W){
 const k=S.length+":"+W.length;h[k]=(h[k]??0)+1;n[S.length]=(n[S.length]??0)+1;
 for(const i of C)go([...S,i],C.filter(j=>G[i].includes(j)),W.filter(s=>F[i].includes(s)));
}
go([],B.map((_,i)=>i),D.flatMap((x,i)=>pc(x)===6?[i]:[]));
if(String(n)!=="1,85,1020,2040,408"||rt[10]!==68||rt[12]!==17||
   h["1:8"]!==85||h["2:1"]!==476||h["2:0"]!==544||h["3:0"]!==2040||h["4:0"]!==408)throw Error("chart");
console.log(h);
~~~
