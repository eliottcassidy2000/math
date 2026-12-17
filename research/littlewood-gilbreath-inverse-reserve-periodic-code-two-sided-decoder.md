# An exact nonlocal Gilbreath reserve, with two decoders around each dyadic depth

The [inverse-Pascal reserve](https://github.com/eliottcassidy2000/math/blob/ad7d94d2e5656c2bc4ecfb831ce00c05db9f3d43/research/weil-gilbreath-exact-pascal-inverse-prefix-reserve.md) minimizes the number of ones over *all* compatible binary tails at stage k. Its general seed search has 2^k choices. The same minimum can instead be computed with one grouped period and only 2^min(h,P−h) states, where P≤k<2P is dyadic and h=k−P. This computes an exact relaxation for the integer problem, not the distribution of future prime gaps.

## Collapse the marked tail into one period

The affine equations for a trial word z are Δ^k z(t)=b(t) for t≥k inside the current marked interval, where Δ=1+backward shift over F2. Obtain a particular solution z₀ by choosing its first k bits zero and sweeping the recurrence. The homogeneous recurrence has both end coefficients one, so it extends in both directions. Since Δ^(2P)=1+shift^(2P), every homogeneous solution is periodic of period dividing Q=2P. Conversely the cyclic kernel on those Q sites gives every possible seed. If the trial length is at most k the minimum is zero directly.

Collapse the particular word into its residue lanes modulo Q. Let a_i and b_i count its ones and zeros in lane i. Choosing homogeneous bit 0 there costs a_i and choosing 1 costs b_i; this remains correct for a partial last period. All remaining choices are on Q coordinates, independent of the length or the shape of the marked trial strip.

* **Near the lower dyadic bound.** The two choices in lanes i and i+P are coupled only by their XOR y_i, since Δ^P=1+shift^P. In the homogeneous kernel y lies in the length-P cyclic kernel of Δ^h. This gives exactly 2^h possible y, and every such y lifts with the first P bits completely free. For y_i=0, the optimal pair cost is min(a_i+a_(i+P), b_i+b_(i+P)); for y_i=1 it is min(a_i+b_(i+P), b_i+a_(i+P)). Enumerate only y and add the independent costs. For h=0 this reduces to the original independent-lane formula.
* **Near the upper dyadic bound.** Writing the Q-bit homogeneous word as v(z), the condition is (1+z)^k v=0 in F2[z]/(1+z)^Q; equivalently v is divisible by (1+z)^(P−h). With s=P−h, each lane choice contributes either zero or the s-bit Taylor residue of z^i modulo (1+z)^s. Run a minimum-cost XOR dynamic program for syndrome zero. It takes O(Q·2^s) updates. The residue columns are the first s binomial coefficients of i modulo 2. At k=2P−1 this is just one parity check: choose the cheaper orientation in each lane, and if parity is wrong pay the cheapest single change.

Thus the exponential part after grouping is O(poly(P)·2^min(h,P−h)), including generation of the small y code. This does not require Hamming costs to be uniform; arbitrary nonnegative costs for flipping or keeping each marked bit first aggregate on the same lanes.

## Genuine prime replay

At 38,873 the binary suffix has length 4,091, beginning at depth 3. The exact greedy reserve, using the same first-crossing rule as the original paper, gives:
```
full gap cap   future appends certified   last cut offset
80             36                        4064
96             32                        4075
128            25                        4016
256            14                        3945
```
The first thirteen cuts in the last row independently match the original replay. For cap 80 the 36 genuine appends end at 39,233 and their largest gap is 32. This tests a finite block. It supplies neither an indefinite cap nor any probabilistic assumption about later prime gaps.

The structural match is to the [ragged Pascal fold](https://github.com/eliottcassidy2000/math/blob/fd7b43f2582940a32c0a3f4a4a9aeeab7848b498/research/hardy-gilbreath-near-dyadic-ragged-gap-pascal-rank.md): dyadic addresses let us keep the marked dependency without enumerating the physical sites. Here the output is a weighted distance to a periodic affine code, not rank. It gives a nonlocal reserve of the kind needed after the [Pintz two-collar obstruction](https://github.com/eliottcassidy2000/math/blob/fc9d2ce1a4fd7565df40486644e404b4bcaccccb/research/littlewood-gilbreath-pintz-two-collar-quantitative-hot-diagonal.md), but still only for a supplied cap.

<details><summary>Exact replay at the tested sizes</summary>

```js
function reserve(b,A,B,k){
 const len=B-A+1;if(k===0){let n=0;for(let i=A;i<=B;i++)n+=b[i];return n;}
 if(len<=k)return 0;
 let P=1;while(2*P<=k)P*=2;const Q=2*P,h=k-P,s=Q-k,D=new Uint8Array(len),wt=new Int32Array(Q),size=new Int32Array(Q),sub=[];
 for(let t=k;t;t=(t-1)&k)sub.push(t);
 for(let i=0;i<len;i++){if(i>=k){let x=b[A+i];for(const t of sub)x^=D[i-t];D[i]=x;}const r=i%Q;wt[r]+=D[i];size[r]++;}
 if(h<=s){
 const w0=new Int32Array(P),w1=new Int32Array(P),hs=[];
 for(let t=h;t;t=(t-1)&h)hs.push(t);
 for(let i=0;i<P;i++){let j=i+P,a=wt[i],b=wt[j],c=size[i]-a,d=size[j]-b;w0[i]=Math.min(a+b,c+d);w1[i]=Math.min(a+d,c+b);}
 let ans=len;const y=new Uint8Array(P);
 for(let seed=0;seed<2**h;seed++){for(let i=0;i<h;i++)y[i]=(seed>>i)&1;
 for(let i=h;i<P;i++){let z=0;for(const t of hs)z^=y[i-t];y[i]=z;}
 let w=0;for(let i=0;i<P;i++)w+=y[i]?w1[i]:w0[i];ans=Math.min(ans,w);}return ans;
 }else{
 const N=2**s;let a=new Int32Array(N),c=new Int32Array(N);a.fill(len+1);a[0]=0;
 for(let i=0;i<Q;i++){let m=0;for(let j=0;j<s;j++)if((j&i)===j)m|=1<<j;const u=wt[i],v=size[i]-u;
 for(let j=0;j<N;j++)c[j]=Math.min(a[j]+u,a[j^m]+v);const t=a;a=c;c=t;}return a[0];
 }
}
function exactReplay(){
 let checks=0;
 for(let L=1;L<=10;L++)for(let k=0;k<L;k++){
  const min=new Map();
  for(let mask=0;mask<2**L;mask++){
   const b=Array.from({length:L},(_,j)=>(mask>>j)&1);
   for(let r=0;r<k;r++)for(let j=L-1;j>=1;j--)b[j]^=b[j-1];
   const key=b.slice(k).join("");const w=mask.toString(2).replace(/0/g,"").length;
   min.set(key,Math.min(w,min.get(key)??L+1));
  }
  for(const [key,w] of min){const b=Array(k).fill(0).concat(key.split("").map(Number));const a=reserve(b,0,L-1,k);if(a!==w)throw Error(JSON.stringify([L,k,key,w,a]));checks++;}
 }return checks;
}
function primeTail(X){
 const co=new Uint8Array(X+1),P=[];for(let n=2;n<=X;n++)if(!co[n]){if(n>2)P.push(n);for(let j=n*n;j<=X;j+=n)co[j]=1;}
 let a=[];for(let j=1;j<P.length;j++){let v=(P[j]-P[j-1])/2,f=[v];for(const x of a){v=Math.abs(v-x);f.push(v);}a=f;}
 let start=a.findLastIndex(x=>x>1)+1;return {p:P.at(-1),start,b:a.slice(start)};
}
function cert(b,cap,max=70){let A=0,out=[];
 for(let k=0;k<max;k++){if(reserve(b,A,b.length-1,k)<cap-1)break;let l=A,r=b.length-1;while(l<r){const m=(l+r)>>1;if(reserve(b,A,m,k)>=cap-1)r=m;else l=m+1;}
 out.push(l);A=l;}return out;
}
const checked=exactReplay();
if(checked!==4072)throw Error("small inverse count");
const t=primeTail(38873);
for(const [h,n,last] of [[40,36,4064],[48,32,4075],[64,25,4016],[128,14,3945]]){
 const b=cert(t.b,h);
 if(b.length!==n||b.at(-1)!==last)throw Error(JSON.stringify(b));
}
```

The short replay uses machine-word masks only at these tested state sizes, not as an implementation limit of the mathematical decoder.

</details>
