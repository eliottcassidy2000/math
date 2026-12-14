# Both rib tolls mod 4 need fewer marked comparisons than one

Start with the atlas's [one-rib next-fold-bit identity](https://github.com/eliottcassidy2000/abstract-structures/blob/77afdbd6062e2a077d3919e39c7790fe6e514412/cards/marked-ray-escape/gilbreath-dyadic-rib-next-fold-bit.md). For n=2^k gaps, k≥1, sum the two full inward edge tolls. Comparison directions are needed only at a symmetric-difference mask of **3^k−2^(k+1)+1** possible sites, which is 2^k−1 fewer than the 3^k−2^k orientation sites of the *single*-edge formula. Here "needed" means they are the orientation-bearing sites in this formula, not an adaptive lower bound on realizable triangles. At a site in both masks the fold directions cancel and leave just the parent-parity XOR.

## Explicit readout

Let A_r(j) denote the absolute-difference triangle. At row r put m=n−1−r, and for an update at j write u=j+1 (1≤u≤m). Left eligibility is u a positive submask of m. Right eligibility is m+1−u a positive submask of m. Let C be the XOR of these marks:
- if left only, opposite parent parity and left parent larger;
- if right only, opposite parent parity and right parent larger;
- if both, opposite parent parity, irrespective of sign.

Then
```
W_L+W_R ≡ a[0]+a[n−1] + 2(a[1]+a[n−2]+a[n/2−1]+a[n/2]+C) mod 4.
```
Indeed add the left formula and its reversal. A shared mark with opposite parent parity has exactly one larger parent, so its two orientation contributions sum to 1. Shared XORs can be calculated directly from top parities by the mod-2 Pascal rule. The same sign mask serves the difference W_L−W_R mod 4, since the sign in front of twice a bit does not matter.

## Count the shared addresses by the first carry

The shared sites on this row are ordered pairs (u,v) of positive submasks of m with u+v=m+1. Let t be the number of trailing ones in m and b=popcount(m). A carry must start at one of the t trailing-one positions. Before that start the summand bits are both zero; at the start both are one. It propagates through the remaining trailing-one positions with two choices per position. It dies at the first zero of m, whose target digit is 1. Each higher 1 in m offers two choices. Hence the intersection size is (2^t−1)2^(b−t), including zero for t=0.

Among m=1,…,2^k−1, the case t=k contributes 2^k−1. For each t=1,…,k−1 the higher bits contribute total weight 3^(k−t−1), giving sum (3^k−1)/2 intersections. The size of one mask over all rows is 3^k−2^k, because a named bit can be outside m, in m only, or in both m and its submask, and the empty submask is removed. Twice its size minus twice the intersection gives 3^k−2^(k+1)+1.

At n=4 the two orientation-bearing sites are the outer comparisons on the row of three entries. The positive tops (4,4,5,5) and (4,4,5,9) have identical top residues mod 4 but different combined toll residues, 3 and 1. The combined read cannot be replaced merely by its top residues. This does not show that a wall path pays both ribs, or that prime gaps give a particular fold sum.

## Replay (1,500 integer tapes)
```js
const mod=(x,m)=>((x%m)+m)%m;
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function assess(a){
 const n=a.length;let x=a.slice(),w=0,C=0,signs=0;
 for(let m=n-1;m>=0;m--){
  w+=x[0]+x.at(-1);
  let hits=0;
  for(let u=1;u<=m;u++){
   const L=(u&m)===u,v=m+1-u,R=(v&m)===v;
   hits+=Number(L&&R);signs+=Number(L!==R);
   const l=x[u-1],r=x[u];
   if((l^r)&1) C^=Number((L&&R)||(L&&!R&&l>r)||(R&&!L&&r>l));
  }
  let t=0;while((m>>t)&1)t++;if(hits!==(2**t-1)*2**(pc(m)-t))throw Error(["hits",m,hits]);
  x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 }
 if(signs!==3**Math.log2(n)-2*n+1)throw Error(["signs",signs]);
 const v=a[0]+a[n-1]+2*(a[1]+a[n-2]+a[n/2-1]+a[n/2]+C);
 if(mod(w,4)!==mod(v,4))throw Error([a,w,v]);
 return mod(w,4);
}
let seed=1;function gen(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%301;}
for(let n of [2,4,8,16,32,64])for(let t=0;t<250;t++)assess(Array.from({length:n},gen));
if(assess([4,4,5,5])!==3||assess([4,4,5,9])!==1)throw Error("collision fixture");
```
