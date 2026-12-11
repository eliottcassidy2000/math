# One residue replaces the fixed-gap Rule 30 obstruction by a slope bound

[Euclid's affine corridor](https://github.com/eliottcassidy2000/math/commit/d69800df2cffff5fdb5118a01d4eb2f0b5588cae), [the mean corridor](https://github.com/eliottcassidy2000/math/commit/c10913065fc5446d493adaee87f335f58928e8d5), and [Euler's averaging improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1797020201682949) use the eventual affine schedule f(qn+r)=pn+b_r. The most constrained residue, r=0, gives a stronger conclusion than either mean: the obstruction depends only on the slope and on the two-adic depth of p, not on p−q.

Let p>q be reduced, p even and q odd, and put x=p/q. Retain the established quantities c_r=b_r−2−x(r−2)≥0 from the corridor. The virtual-row comparison forces b_0≤0, so c_0≤2(x−1). Compare only the source times qn−1, using source left-rim offset s. The exact formula at r=0 is

    H = x s + 2c_0 − c_(-2−s mod q)
      ≤ (s+4)x−4.

It is valid for any wrap count and also for q=1. The source residue has always existed; the comparison just requires n large enough.

Suppose source column s has exact period P=2^j, and the target prefix ending at H_0 has period dividing 2^k, where k < j+v_2(p). A negative H gives constant zero. Otherwise, if (s+4)x−4 < H_0+1, the target column lies in that prefix and sampling it every p steps yields period at most 2^(max(0,k−v_2(p)))<P. The source sampled every odd q steps still has period P. This contradiction proves the slope criterion.

## Verified barriers

Use the same prefix H_0=87,866 of period 16. The rows use a smaller-period source whenever the numerator has more factors of two.

| v₂(p) | Source column | Exact source period | Forbidden p/q (strict upper bound) |
|---:|---:|---:|---:|
| 1 | 400 | 16 | 87,871/404 ≈ 217.502 |
| 2 | 29 | 8 | 87,871/33 ≈ 2662.758 |
| 3 | 8 | 4 | 87,871/12 ≈ 7322.583 |
| ≥4 | 3 | 2 | 87,871/7 ≈ 12553.000 |

In particular every even-numerator slope below 217.502… is excluded without **any** restriction on the absolute gap. Together with Euclid's exclusion of odd numerators in the expanding affine setting, this covers all reduced expanding slopes below that bound. It does not settle arbitrary unbounded self-embeddings. In particular, extending this method to arbitrarily large slopes would require a new theorem about the growth of the temporal plateaus or a different invariant.

## Exact packed replay

```js
const W=87867,M=(1n<<BigInt(W))-1n;
const F=x=>((x<<2n)^((x<<1n)|x))&M;
let x=1n;
for(let i=0;i<2*W;i++)x=F(x);
const C=[];let y=x;
do{C.push(y);y=F(y)}while(y!==x&&C.length<32);
if(C.length!==16||y!==x)throw Error("prefix period");
for(const [i,s] of [400,29,8,3].entries()){
 const b=C.map(v=>Number(v>>BigInt(s)&1n));
 let P=b.findIndex((_,j)=>j>0&&b.every((v,k)=>v===b[(k+j)%b.length]));
 if(P<0)P=16;
 if(P*(1<<i)!==16)throw Error("source period");
 console.log({v2:pDepth(i),s,P,slopeNumerator:W+4,slopeDenominator:s+4});
}
function pDepth(i){return i<3?i+1:">=4";}
```
