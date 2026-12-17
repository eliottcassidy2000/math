# Exact multi-cut loss on a binary Pascal suffix

The [single-cut bound](https://github.com/eliottcassidy2000/math/blob/71c8745008ba1ccade766cc0ae784add5940e738/research/weil-gilbreath-sharp-single-cut-loss-and-all-cut-profile.md) computes the most edits a one-block shift can save. For any cut jump A→B with 1≤A<B≤Q, the exact greatest possible saving also takes just one walk down the common high binary digits. In particular the aligned jump A→A+2^j, with 2^j dividing A, costs **no more** than lifting the single first block A→A+1.

Let Q and P be powers of two as in the pinned decoder. Define a number R(Q,A,B;w,f), with a uniform weight w on each raw lane coordinate except at its newest coordinate, where the weight is w−f; here f=0 or 1. For 0≤A<B≤Q, write H=Q/2. Then

    A=0:              R = wQ−f
    B≤H:              R = R(H,A,B;2w,f)
    A≥H:              R = R(H,A−H,B−H;w,f)
    0<A<H<B:          R = wH−f.

The first rule takes precedence. For A=B the radius is zero. Put R₀=R(Q,A,B;1,0). Then the sharp maximum over tapes of the same-endpoint drop D_A−D_B is

    P R₀−1    if either common parity is allowed;
    P R₀      if a parity is prescribed.

The code for the monochromatic-band criterion already fixes the one newest-coordinate puncture in lane zero. This proof does not compare minima attained at different prime endpoints.

## Proof

Use the Boolean prefix monomial codes C_A⊂C_B on one lane, as in the pinned proof. In any Hamming pseudometric, the largest difference between distances to nested codes equals max_(x∈C_B) dist(x,C_A). For the upper bound use a nearest point in C_B and the triangle inequality; equality is attained at a maximizer in C_B itself.

If A=0, the smaller code is zero and the larger contains the all-ones mask, giving the full weight. If B≤H, both codes repeat their halves, doubling the common weight and retaining just one decrement on the combined newest coordinate. If A≥H, both codes have the form (u,u+v), where u is unrestricted and v belongs to the respective prefix code at H. For an XOR disagreement on coordinate j one may change either physical bit; the exact cost is the minimum of its two weights. This leaves uniform w with the same single decrement. These transformations give the two recursive rules.

In the crossing case the smaller code contains both constants, so the distance of *every* tape to it is at most the integer floor of half the total weight: wH−f. The larger code contains a word with opposite constant halves: use just the monomial of mask H. Every word in the smaller code repeats. The opposite-half witness must disagree exactly once per lane pair before puncturing, and one can choose the mismatch at the reduced-weight position. Thus its distance is precisely wH−f, proving sharpness and ending the recursion. The choices for the P lanes are independent under the newest-coordinate convention; the prescribed-one affine shift can be applied to both codes together.

For an aligned jump of width 2^j, the common higher bits of A and B−1 peel off before reaching A'=0, B'=2^j. Each peeled zero doubled the weight. Hence R₀=Q/2^popcount(A), independent of j, exactly as in the single-cut case. Across general seams, adding single-cut worst cases may be loose by a large factor. For example from A=4 to B=8 at Q=8 and P=256 the sharp new all-tape drop is 1,023, not the sum 2,300 of the four sharp individual drops.

## Actual prime replay through 1,000,000

The table lists all jumps of at least two blocks for P=256, Q=8. Maxima are evaluated on the same endpoint. Neither this finite comparison nor the all-tape radius is an infinite result about prime runs.

| Cuts A→B | Max drop | First ending prime | Ties |
|---|---:|---:|---:|
| 1→3 | 249 | 552,709 | 1 |
| 1→4 | 278 | 564,103 | 1 |
| 1→5 | 467 | 744,829 | 3 |
| 1→6 | 513 | 806,893 | 2 |
| 1→7 | 653 | 548,869 | 1 |
| 1→8 | 763 | 744,829 | 5 |
| 2→4 | 177 | 562,613 | 1 |
| 2→5 | 377 | 744,829 | 3 |
| 2→6 | 425 | 806,893 | 2 |
| 2→7 | 547 | 749,027 | 5 |
| 2→8 | 673 | 744,829 | 7 |
| 3→5 | 269 | 796,871 | 7 |
| 3→6 | 323 | 796,871 | 5 |
| 3→7 | 444 | 261,881 | 14 |
| 3→8 | 572 | 796,567 | 2 |
| 4→6 | 309 | 796,871 | 4 |
| 4→7 | 432 | 796,171 | 12 |
| 4→8 | 560 | 796,267 | 6 |
| 5→7 | 263 | 842,519 | 1 |
| 5→8 | 364 | 842,399 | 3 |
| 6→8 | 292 | 356,831 | 1 |

The first replay verifies 148 ordinary and punctured radius comparisons, plus focused checks of the aligned identity. The second builds the exact prime profile using the pinned decoder's weighted folds.

```js
console.log((()=>{
function pop(x){let h=0;while(x){x&=x-1;h++}return h}
const lut=Q=>Array.from({length:1<<Q},(_,x)=>{
 let s=0;for(let i=0;i<Q;i++){let t=0;for(let j=0;j<Q;j++)if((j&i)===j)t^=x>>j&1;s|=t<<i}return s;
});
function dist(Q,A,z,f,C){
 const m=(1<<Q)-1-f;let d=Q;
 for(let y=0;y<1<<A;y++)d=Math.min(d,pop((z^C[y])&m));
 return d;
}
function rad(Q,A,B,w=1,f=0){
 if(A===B)return 0;
 if(A===0)return w*Q-f;
 const H=Q/2;
 if(B<=H)return rad(H,A,B,2*w,f);
 if(A>=H)return rad(H,A-H,B-H,w,f);
 return w*H-f;
}
let checks=0,table=[];
for(let Q of [2,4,8]){
 const C=lut(Q);
 for(let A=0;A<Q;A++)for(let B=A+1;B<=Q;B++){
  let rd=[0,0];
  for(let f=0;f<2;f++)for(let x=0;x<1<<B;x++)rd[f]=Math.max(rd[f],dist(Q,A,C[x],f,C));
  if(rd.some((x,f)=>x!==rad(Q,A,B,1,f)))throw Error([Q,A,B,rd]);checks+=2;
  const w=B-A;
  if((w&(w-1))===0&&A%w===0){
   if(rd[0]!==Q/2**pop(A)||rd[1]!==rd[0]-1)throw Error([Q,A,B,rd]);checks+=2;
  }
  if(Q===8&&[[2,4],[3,5],[4,8],[5,8],[6,8]].some(([a,b])=>a===A&&b===B))table.push([A,B,...rd]);
 }
}
return {checks,table};
})())
```

```js
console.log((()=>{

function profile(C0,C1,out,base=0){
 const H=C0.length/2;
 if(C0.length===1){out[base]=C0[0];return;}
 const E0=[],E1=[],X0=[],X1=[];
 for(let j=0;j<H;j++){
   const [a,b,c,d]=[C0[j],C1[j],C0[j+H],C1[j+H]];
   E0.push(a+c);E1.push(b+d);
   X0.push(Math.min(a+c,b+d));X1.push(Math.min(a+d,b+c));
 }
 profile(E0,E1,out,base);
 profile(X0,X1,out,base+H);
}
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function bank(Q,free){
 return Array.from({length:1<<Q},(_,x)=>{
  const out=new Int32Array(Q+1);
  profile(Array.from({length:Q},(_,j)=>free&&!j?0:x>>j&1),
          Array.from({length:Q},(_,j)=>free&&!j?0:1-(x>>j&1)),out);
  return out;
 });
}
function census(B=1000000,P=256,Q=8){
 const c=new Uint8Array(B+1),g=[],end=[];let p=0;
 for(let i=2;i<=B;i++){if(c[i])continue;if(i*i<=B)for(let j=i*i;j<=B;j+=i)c[j]=1;
 if(i>2){if(p){g.push(((i-p)/2)&1);end.push(i);}p=i;}}
 const B0=bank(Q,true),B1=bank(Q,false),out=[];
 for(let a=1;a<Q;a++)for(let b=a+2;b<=Q;b++)out.push([a,b,-1,0,0]);
 for(let n=Q*P-1;n<g.length;n++){
  const D=new Int32Array(Q+1);
  for(let r=0;r<P;r++){let x=0;for(let b=0;b<Q;b++)x|=g[n-b*P-r]<<b;
   const h=(r?B1:B0)[x];for(let a=1;a<Q;a++)D[a]+=h[a];}
  for(const row of out){const d=D[row[0]]-D[row[1]];if(d>row[2]){row[2]=d;row[3]=end[n];row[4]=0;}if(d===row[2])row[4]++;}
 }
 return out;
}
return census();
})())
```
