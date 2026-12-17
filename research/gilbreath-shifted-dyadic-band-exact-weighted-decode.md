# Exact physical edit distance for a shifted Gilbreath parity band

[The lane-minority theorem](https://github.com/eliottcassidy2000/math/blob/45e3d38077c5a43c7fa4d033b5652980cef5575e/research/weil-gilbreath-constant-dyadic-band-exact-gap-edit-distance.md) treats depths [P,QP), P a power of two. The full shifted band [AP,QP), 1≤A<Q, can still be decoded in O(PQ) operations, even with unequal nonnegative edit weights. The kernel is no longer simply a collection of repetition lanes.

Apply the inverse low Pascal transform per output block. For a zero band each high lane must now yield zeros at all high indices ≥A. The common band color is immaterial to the optimization: changing the newest gap bit complements all depth reports, so make address (block 0, lane 0) free when the color is not prescribed. For prescribed one, XOR that raw bit with one before forming costs, retaining its weight.

Pad the high length Q to the next power of two N with zero costs on padded raw positions. Padding is exact: after choosing the first Q coordinates of the raw vector, high output is prescribed to be zero at the additional indices j≥Q by choosing the padded input bit j in order (the transform is unit lower triangular). At each step this cannot change earlier outputs. Write C_A^N for the low-prefix Pascal evaluation code, spanned by submask-incidence columns of indices 0 through A−1. This is precisely the high zero-suffix condition by Pascal involution.

For N=2h, the high digit splits the transform. If A≤h, every codeword is (u,u) with u in C_A^h, so replace the respective two costs by their sum for each possible bit. If A>h, every codeword is (u,u XOR v) with u unrestricted and v in C_(A−h)^h. Minimize independently over each coordinate of u: the cost at v=0 is min(a+c,b+d), at v=1 min(a+d,b+c), where left costs are a,b and right costs c,d. Recurse only on v. There is no search tree: the total high lane lengths scanned are less than 2N. The same reduction stores argmins to reconstruct physical edits. This is a weighted Pascal-prefix decoding result, not control of what actual primes do at unbounded depths.

## Finite census

On consecutive odd primes through 1,000,000, take P=256, Q=8, all eligible endpoints. These minima are over either target color, with arbitrary unit-cost half-gap parity flips:

| Starting depth | Minimum edits | First ending prime attaining minimum | Number of tied endpoints |
|---:|---:|---:|---:|
| 256 | 658 | 36,821 | 1 |
| 512 | 574 | 32,987 | 3 |
| 768 | 471 | 406,559 | 3 |
| 1024 | 455 | 406,559 | 6 |
| 1280 | 289 | 43,597 | 11 |
| 1536 | 222 | 91,621 | 1 |
| 1792 | 97 | 548,869 | 1 |

In particular the shorter [768,2048) interval still requires at least 471 flips everywhere tested. Compare the cut, not just the number of rows: moving 768 to 1024 loses only 16 edits from the worst-case guarantee over this census, while moving 1024 to 1280 loses 166. The nonlinear branch is a min-plus composition of an XOR pair, rather than an independent lane minority.

## Replay

```js
function decode(C,A){
  while(C.length>1){
    let h=C.length/2,B=[];
    if(A<=h){for(let i=0;i<h;i++) B.push([C[i][0]+C[i+h][0],C[i][1]+C[i+h][1]]);}
    else {for(let i=0;i<h;i++){let [a,b]=C[i],[c,d]=C[i+h];B.push([Math.min(a+c,b+d),Math.min(a+d,b+c)]);}A-=h;}
    C=B;
  }return A===0?C[0][0]:Math.min(...C[0]);
}
function census(B=1000000,Q=8,P=256,As=[1,2,3,4,5,6,7]){
const composite=new Uint8Array(B+1),g=[],end=[];
for(let p=2,last=0;p<=B;p++){if(composite[p])continue;if(p*p<=B)for(let j=p*p;j<=B;j+=p)composite[j]=1;if(p>2){if(last){g.push(((p-last)/2)&1);end.push(p)}last=p;}}
const pop=x=>{let w=0;while(x){x&=x-1;w++}return w};
const table=As.map(A=>Array.from({length:2},(_,r)=>Array.from({length:1<<Q},(_,w)=>decode(Array.from({length:Q},(_,j)=>!(r||j)?[0,0]:(w>>j&1)?[1,0]:[0,1]),A))));
const out=As.map(A=>[A,Infinity,0,0]);
for(let n=P*Q-1;n<g.length;n++){const costs=As.map(()=>0);for(let r=0;r<P;r++){let w=0;for(let b=0;b<Q;b++)w|=g[n-b*P-r]<<b;for(let i=0;i<As.length;i++)costs[i]+=table[i][Number(r!==0)][w];}costs.forEach((a,i)=>{let row=out[i];if(a<row[1]){row[1]=a;row[2]=end[n];row[3]=0;}if(a===row[1])row[3]++;});}
return out;
}
function verify(){
 let checks=0;
 for(let Q=2;Q<=9;Q++)for(let A=0;A<Q;A++)for(let w=0;w<1<<Q;w++){
   let N=1;while(N<Q)N*=2;
   let C=Array.from({length:N},(_,j)=>j>=Q?[0,0]:(w>>j&1)?[1+j%3,0]:[0,1+j%3]);
   let best=Infinity;
   for(let z=0;z<1<<A;z++){
      let v=z;
      for(let k=1;k<N;k*=2)for(let j=0;j<N;j++)if(j&k)v^=((v>>(j^k))&1)<<j;
      best=Math.min(best,C.reduce((t,a,j)=>t+a[(v>>j)&1],0));
   }
   if(decode(C,A)!==best)throw Error([Q,A,w]);
   checks++;
 }return checks;
}
if(verify()!==8192)throw Error("weighted exact checks");
const result=census();
if(String(result.map(row=>row[1]))!=="658,574,471,455,289,222,97")throw Error("census");
console.log(result);
```
