# Averaging the Rule 30 affine corridor halves the window cost of the gap

[Euclid's periodic-affine obstruction](https://github.com/eliottcassidy2000/math/commit/d69800df2cffff5fdb5118a01d4eb2f0b5588cae) bounded the target left-rim offset by s+2d, once q>(s+2)d. Averaging all occupied lifts gives essentially s+d with a much smaller slope restriction. The source model and the meaning of the rim coordinates are the same as in that note.

Suppose an induced embedding of the bare n+2 tower eventually has f(qn+r)=pn+b_r with reduced p/q, p even, q≥3 odd, d=p−q>0, x=p/q. Let column s have exact eventual period P>1, where P is a power of two, and suppose the entire left prefix through H_0 has period dividing P. Then an embedding is impossible whenever

    s+d+2+(s+4)d/q < H_0+1.

If q>2d, the +2 can be removed. These conditions compare the size of the **integer** target offset to H_0, which explains the strict H_0+1.

## Average the lift rather than choosing the smallest intercept

Use Euclid's corridor, which does not require a monotone embedding:

    c_r := b_r − [2+x(r−2)] ≥ 0,
    b_0 ≤ 0, and b_r ≤ p for r≥1.

The b_r are pairwise distinct modulo p. Among r=1,…,q−1 their mean is therefore no larger than the mean of the q−1 largest distinct integers through p, namely d+q/2+1. Subtracting the mean lower corridor shows that some r≥1 satisfies

    c_r ≤ d/2+1+2d/q.

Explicitly the mean of 2+x(r−2) for r=1,…,q−1 is p/2−2d/q. If q>2d, the lower corridor for r=0 is greater than −1, hence b_0=0. Then r≥1 cannot have b_r=p by distinctness, so the estimate on c_r improves by 1.

Now compare at time qn+r−1 with source left offset s. Write 2r−2−s=qj+r' with 0≤r'<q. The target left offset is

    H = 2b_r−2−pj−b_r' ≤ 2b_r−4−x(2r−4−s) = x s+2c_r.

The inequality is the lower corridor for b_r'. It works for **any** wrap count j, even negative, so there is no separate large-q wrap argument. Substituting the average bound gives the theorem. If H<0 the target is constant zero. Otherwise H≤H_0 and advancing on the target by p reduces its period to at most P/2, whereas advancing on the source by the odd q preserves exact period P.

## Verified windows

The period data are Euclid's windows, replayed below. For all q>2d they now exclude the following gaps (odd d is implicit); the full inequalities above can give more at larger q or apply even below 2d.

| s | H_0 | P | all d up to at q>2d |
|---:|---:|---:|---:|
| 8 | 28 | 4 | 15 |
| 29 | 399 | 8 | 354 |
| 400 | 87866 | 16 | 87265 |

For example the 87,867-wide replay excludes d up to 87,265 for q>2d, in place of the previous 43,733 bound for q>402d. This is an infinite family of forbidden slopes, not a proof against arbitrary self-embeddings or every numerator in those gaps.

```js
const W=87867,T=2*W,mask=(1n<<BigInt(W))-1n;
const F=x=>((x<<2n)^((x<<1n)|x))&mask;
let x=1n;
for(let i=0;i<T;i++)x=F(x);
const C=[];let y=x;
do { C.push(y); y=F(y); } while(y!==x&&C.length<32);
if(y!==x)throw Error("not a closed cycle");
for(const [s,H,P] of [[8,28,4],[29,399,8],[400,87866,16]]){
 const a=C.map(b=>Number((b>>BigInt(s))&1n));
 const m=(1n<<BigInt(H+1))-1n;
 let p=a.findIndex((_,j)=>j>0&&a.every((v,i)=>v===a[(i+j)%a.length]));
 if(p<0)p=a.length;
 if(p!==P||!C.every((b,i)=>(b&m)===(C[(i+P)%C.length]&m)))throw Error("period");
 console.log({s,H,P,dmax:H-s+1-Math.ceil((s+4)/2)});
}
```
