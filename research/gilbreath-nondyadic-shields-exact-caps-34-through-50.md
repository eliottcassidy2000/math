# Exact Gilbreath wall-shield widths at every even cap 34 through 50

A width-w shield at cap M is a fixed prefix whose left wall is always 0 or 1 under every suffix using only 0 and M. The [census through 32](https://github.com/eliottcassidy2000/abstract-structures/blob/ddaba656f3d4c5649278be7bc388fd4a4760b816/abstract-concepts/gilbreath-shield-widths-through-32-and-free-doubling.md) is extended below. The widths are global minima for this tail model. The counts marked “midpoint” are not claimed to count all shortest shields.

| Cap | Minimum width | Witness | Witness wall period | Shortest shields counted |
|---:|---:|:---|---:|---:|
| 34 | 8 | 1, 0, 0, 2, 4, 5, 0, 17 | 8 | 829 (midpoint) |
| 36 | 7 | 1, 2, 4, 1, 6, 6, 18 | 4 | 4 (all) |
| 38 | 8 | 0, 1, 3, 1, 4, 6, 0, 19 | 8 | 372 (midpoint) |
| 40 | 7 | 1, 2, 4, 6, 6, 0, 20 | 1 | 13 (all) |
| 42 | 8 | 1, 0, 2, 3, 6, 6, 0, 21 | 8 | 157 (midpoint) |
| 44 | 8 | 1, 2, 2, 4, 6, 6, 0, 22 | 1 | 1057 (midpoint) |
| 46 | 8 | 1, 2, 0, 3, 8, 8, 0, 23 | 8 | 47 (midpoint) |
| 48 | 7 | 1, 2, 4, 8, 8, 0, 24 | 1 | 52 (all) |
| 50 | 8 | 1, 1, 2, 4, 8, 8, 0, 25 | 8 | 19 (midpoint) |

At cap 36 all four shortest shields have period four. At cap 40 the period split is 4 of period one and 9 of period four; at cap 48 it is 37 and 15. In particular an even cap divisible by four need not drop the minimum width: cap 44 still needs eight, while cap 40 needs seven.

## Why one fixed drive gives an all-tail upper bound

With an unrestricted last cell one must survive both 0/M drives. At a midpoint terminal cell the two drives agree, so it stays M/2 forever. Delete that terminal cell and test the shorter strip against **one** fixed drive M/2. This reduces the width-eight upper-bound search to the size of a width-seven search. It is not used for the lower bound. A safe strip obeys x_i≤2^i by induction on the width of its left prefix, using x_(t,i+1)≤x_(t,i)+x_(t+1,i). The full two-drive scan exhausts the shorter bounded box; zero survivors certify that no shorter shield was missed, because any shorter one can be padded with zeros. Direct verification of each midpoint witness needs only one deterministic orbit up to its first repetition.

## Replay

The mixed-radix box keeps this calculation independent of any putative midpoint necessity. In-place deletion yields the same greatest invariant set as synchronous deletion: no truly safe vertex is ever removed, and a fixed point survives both drives.

```js
function scan(M,m){
 const R=Array.from({length:m},(_,i)=>1+Math.min(M,2**i)),P=[1];for(const q of R)P.push(P.at(-1)*q);
 const N=P.at(-1);if(N>10**7)return null;
 const A=new Uint32Array(N),B=new Uint32Array(N),V=new Uint8Array(N);let live=N,x=Array(m).fill(0);
 V.fill(1);
 for(let i=0;i<N;i++){
  let a=0,valid=true;
  for(let j=0;j<m-1;j++){const d=Math.abs(x[j]-x[j+1]);if(d>=R[j]){valid=false;break;}a+=d*P[j];}
  A[i]=valid? a+x[m-1]*P[m-1]:N;
  B[i]=valid&&M-x[m-1]<R[m-1]?a+(M-x[m-1])*P[m-1]:N;
  for(let j=0;j<m;j++){if(++x[j]<R[j])break;x[j]=0;}
 }
 let hist=[live];
 while(live){let count=0;for(let i=0;i<N;i++)if(V[i]&&(!V[A[i]]||!V[B[i]])){V[i]=0;count++;}if(!count)break;live-=count;hist.push(live);}
 const w=[],per={},last={},start={};
 for(let i=0;i<N;i++)if(V[i]){
  let k=i;const x=R.map(z=>{let a=k%z;k=(k-a)/z;return a;});
  if(w.length<3)w.push(x);const j=x.at(-1);last[j]=(last[j]??0)+1;
  const T=2**Math.ceil(Math.log2(m)),a=Array.from({length:T},(_,t)=>x.reduce((s,v,i)=>s^((i&t)===i?v&1:0),0));
  let p=1;while(a.some((v,j)=>v!==a[j%p]))p*=2;per[p]=(per[p]??0)+1;
  const k0=a[0];start[k0]=(start[k0]??0)+1;
 }
 return {M,m,N,live,w,per,last,start,sweeps:hist.length-1};}
const data=[[34,[1,0,0,2,4,5,0,17],8,"11111011"],[36,[1,2,4,1,6,6,18],4,"1110"],[38,[0,1,3,1,4,6,0,19],8,"01110110"],[40,[1,2,4,6,6,0,20],1,"1"],[42,[1,0,2,3,6,6,0,21],8,"11101111"],[44,[1,2,2,4,6,6,0,22],1,"1"],[46,[1,2,0,3,8,8,0,23],8,"11101111"],[48,[1,2,4,8,8,0,24],1,"1"],[50,[1,1,2,4,8,8,0,25],8,"10101011"]];
const counts={36:4,40:13,48:52};
function verify(M,x){
 if(x.at(-1)!==M/2)throw Error("midpoint");
 const seen=new Set();
 while(!seen.has(x.join(","))){
  if(x[0]>1)throw Error("unsafe");
  seen.add(x.join(","));
  x=x.map((a,i)=>Math.abs(a-(x[i+1]??0)));
 }
}
for(const [M,x] of data){
 verify(M,x);
 if(scan(M,x.length-1).live)throw Error("not shortest");
 if(counts[M]&&scan(M,x.length).live!==counts[M])throw Error("census");
}
```

Nothing here asserts that prime gaps form one of the extreme tails, or that a low global cap is necessary for a safe wall.
