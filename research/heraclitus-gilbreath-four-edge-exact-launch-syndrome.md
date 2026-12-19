# Exact four-edge cooling, with the actual launch syndrome

This extends [Cauchy's exact three-edge phase test](https://github.com/eliottcassidy2000/math/blob/40b0f249a8c776fc327a26c89a2e7ba1a1c0748d/research/cauchy-gilbreath-cooling-syndrome-reachability-and-sharp-three-phase-test.md) and [the phase-conditioned next-stage calculation](https://github.com/eliottcassidy2000/math/blob/433706d08e058834dd426305b20b6aa11fb5c70a/research/gilbreath-prime-299903-parity-conditioned-cooling-cutoffs.md). It keeps the *actual integral* first eight cells of the original right edge before its binary suffix, then certifies conditional renewals. All depths here are absolute (the newest half-gap sits at depth 0).

At prime 299,903 and launch cap 64, all four newly appended edges are permanently binary from depth **147**, and this is exact. Launch vector (3,1,64,30) still has internal heat at depth 146 and loses it at 147. In contrast, replacing the reachable state at depth 8 by the entire cap box makes the exact worst answer **163** on the *same* old suffix. Dropping the short nonbinary prefix thus loses 16 depths even if the remainder is otherwise followed exactly.

## Exact transfer and reachable masks

Let B be the actual right edge of consecutive-prime half-gap differences. The four-state row update is simultaneous:
```
x'_1=|x_1−B(t)|;  x'_j=|x_j−x_(j−1)|  for j=2,3,4 .
```
A mask records the four initial parities, first column the low bit. The induced map on masks at each depth is affine triangular over F₂ with unit diagonal, so images of distinct launch masks are still distinct at the same depth. No phase is deleted simply because its pulse count is poor. The exact search starts from every vector of its mask, deduplicates equal new vectors at each step, and prunes the Boolean cube only once the old driver is binary (at depth 8). The executable census below initially discards cold inputs even before depth 8 **only after checking that they cannot outlive the hot-start maxima**, as follows: enumerate the 16 binary launches separately, reusing the same integer recurrence through the nonbinary prefix. Additionally, the replay keeps every cold intermediate state through depth 8 before reverting to pruning. Thus no nonbinary-prefix reheating is omitted. A folded pulse replay then uses the actual phase-specific first depth at which all four coordinates stay binary.

Column mask, exact all-four cutoff, pulses in the fourth edge from depth 147 to its end, pulses from its own cutoff, pulses on [147,512):
```
0	119	12846	12858	180
1	125	12911	12925	192
2	128	12862	12872	195
3	147	12797	12797	183
4	126	12972	12988	177
5	110	12907	12925	165
6	128	12858	12867	168
7	143	12923	12925	180
8	118	12998	13015	185
9	124	12933	12942	173
10	129	12982	12991	170
11	146	13047	13048	182
12	124	12872	12879	188
13	107	12937	12959	200
14	127	12986	12997	197
15	144	12921	12923	185
```

At depth 145 only launch masks 3 and 11 can still be hot; at depth 146 only 3 can. On the full remaining edge the slowest mask **is** the weakest reserve (12,797 pulses), unlike the prior width-three phenomenon; on the smaller window [147,512) mask 3 gives 183, while the unconditional minimum is 165. Whether conditioning pays depends on the renewal window. In particular combining a worst depth from one mask and a weak short reserve from another would lose information.

## Next capped batch

Use the [standard batch threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md), with [exact prices 63,126,127 at widths 1,2,3](https://github.com/eliottcassidy2000/math/blob/24b556535fd4be82676544d5e1a4c3b96467e49c/research/cauchy-gilbreath-small-width-cooling-prices-249-appends.md). For each mask integrate its actual fourth parity edge; start counting at that mask's exact cooling depth. The worst result over masks is valid without knowing the future launches. The table gives batch, worst coupled cutoff vs starting everyone at 147, and the two extremal masks:
```
1	279	297	7	5
2	407	435	3	5
3	408	437	3	5
7	713	730	10	10
15	1420	1425	15	12
31	3154	3182	3	5
63	8219	8238	12	9
95	17301	17321	6	5
127	24531	24531	3	3
```
So 4+63 are cold by 8,219 instead of 8,238, 4+95 by 17,301 instead of 17,321. For 4+127 the gain is zero; mask 3 limits both. The old larger multi-stage global guarantee is not challenged here. The new result prices reachability and gives exact startup masks, not a theorem on indefinitely replenishing the prime-2 guard.

## Standalone replay

```js
const P=[],X=299903,S=new Uint8Array(X+1);for(let p=2;p<=X;p++)if(!S[p]){if(p>2)P.push(p);for(let j=p*p;j<=X;j+=p)S[j]=1;}
const B=new Uint8Array(P.length-1);
for(let n=0;n<B.length;n++){
 let c=(P[n+1]-P[n])/2;for(let j=0;j<=n;j++){let u=B[j];B[j]=c;c=Math.abs(c-u);}
}
if(B.length!==25987 || String(B.slice(0,8))!=="6,1,4,1,1,2,0,2" || B.slice(8).some(x=>x>1))throw Error("boundary");
function exact(B,D,H=64,d=4){
 const M=H+1, pow=Array.from({length:d},(_,j)=>M**j),max=M**d;
 let seen=new Uint16Array(max), stamp=0, ans=[];
 const n0=(1+(H>>1))**d;
 const raw=new Int32Array(n0), tmp=new Int32Array(n0);
 const pa=new Uint8Array(M*M);
 for(let x=0;x<M;x++)for(let y=0;y<M;y++)pa[x+M*y]=Math.abs(x-y);
 for(let phase=0;phase<1<<d;phase++){
  let cur=raw,nxt=tmp,n=0,late=Array(d).fill(D),peak=0,result=[];
  function init(j,state,hot){if(j===d){if(D<8||hot)cur[n++]=state;return;}for(let h=(phase>>j)&1;h<=H;h+=2)init(j+1,state+pow[j]*h,hot||h>=2);}
  init(0,0,false);
  for(let t=D;n&&t<B.length;t++){
   if(++stamp>=65535){seen.fill(0);stamp=1;}
   let k=0;
   for(let j=0;j<n;j++){
    let x=cur[j], z=0, p=B[t],hot=false;
    for(let l=0;l<d;l++){const y=x%M;x=(x-y)/M;const q=pa[y+M*p];if(q>1){late[l]=t+2;hot=true;}z+=q*pow[l];p=y;}
    if((t+1<8||hot)&&seen[z]!==stamp){nxt[k++]=z;seen[z]=stamp;}
   }
   if(k>peak)peak=k;
   result.push(k);
   n=k;[cur,nxt]=[nxt,cur];
  }
  ans.push([phase,late,peak,result.length]);
 }return ans;
}
const A=exact(B,0), R=exact(B,8);
if(String(A.map(x=>Math.max(...x[1])))!=="119,125,128,147,126,110,128,143,118,124,129,146,124,107,127,144")throw Error("phase table");
if(Math.max(...R.map(x=>Math.max(...x[1])))!==163)throw Error("reset");
const output=[[],[],[],[],[],[],[],[],[]], widths=[1,2,3,7,15,31,63,95,127];
for(let p=0;p<16;p++){
 const x=Array.from({length:4},(_,j)=>(p>>j)&1), C=[0],d=Math.max(...A[p][1]);
 for(let t=0;t<B.length+4;t++){
  C.push(C.at(-1)+x[3]);
  for(let j=3;j>=0;j--)if(t<B.length+j)x[j]^=j?x[j-1]:B[t]&1;
 }
 for(let i=0;i<widths.length;i++){
  const k=widths[i],h=k<=3?[0,63,126,127][k]:2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2+1;
  const find=t=>{let j=t;while(C[j]-C[t]<h)j++;return j;};
  output[i].push([find(d),find(147)]);
 }
}
const max=output.map(v=>[Math.max(...v.map(x=>x[0])),Math.max(...v.map(x=>x[1]))]);
if(JSON.stringify(max)!=="[[279,297],[407,435],[408,437],[713,730],[1420,1425],[3154,3182],[8219,8238],[17301,17321],[24531,24531]]")throw Error(max);
```

## Transfer to the fixed synthetic 1,2,2,… synchronizer

There is a separate sharp-in-order improvement to the height dependence of the upper bound, without computing new integer states. The [moving-suffix recurrence](https://github.com/eliottcassidy2000/math/blob/acafa63adcd8c2194768b30cb9469174899a7ae2/research/gauss-gilbreath-universal-cap-two-synchronizer.md) for this fixed word is X_j(t+1)=|X_j(t)−X_(j−1)(t+1)|, with X_(-1)(t)=1. Number the n old positions from j=0, and shear time by putting Y_j(u)=X_j(u−j). For u≥n−1 all coordinates exist and Y_j(u+1)=|Y_j(u)−Y_(j−1)(u)|, now with simultaneous old parents and constant binary driver 1. The cap is still H. Apply the existing arbitrary-binary-strip pulse bound from the linked shared batch theorem: a sufficient *number of appends* is
```
 n−1 + 2^floor(log2 n)(H−2) + (n−1)(n+2)/2 + 1       (H≥2).
```
The first n−1 steps are only to make the skew initial row available; unshearing does not cost any further time since X_j(t)=Y_j(t+j). This upper bound is O(H n+n²), improving the H-dependence of the [position-by-position Pascal estimate](https://github.com/eliottcassidy2000/math/blob/bd164acf8ebd71dfc02f594a4df16b0b34599dad/research/gilbreath-universal-synchronizer-sparse-pascal-pulse-law.md) when height dominates. Take the smaller bound in regimes where an earlier one is better. No realization as prime gaps is asserted.
