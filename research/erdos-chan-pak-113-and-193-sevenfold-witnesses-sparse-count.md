# Exact sevenfold companions for 113 and 193, and the four-reversal cost of 113

**FINITE-EXACT** witnesses toward the [Chan–Pak spectrum](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17); no claim of coverage for every prime.

The [seven-shell census](erdos-chan-pak-circulant-shell-prime-observers.md#all-marked-seven-vertex-shells) gives companions for two primes, and the smaller counts can also be realized explicitly. These are exact integer pairs, unlike residue steering.

| Count | Vertices of the displayed board | Feedback-arc number of the displayed board | Construction |
| ---: | ---: | ---: | --- |
| 113 | 7 | 4 | Reverse (0,3), (0,5), (1,6), (2,5) from the increasing order. |
| 791 | 9 | 6 | Mask 16, mark mask 26; plug a transitive triple into the marked vertex. |
| 193 | 9 | 2 | Reverse (0,5), (2,8) from the increasing order. |
| 1351 | 11 | 5 | Mask 344, mark mask 8; plug a transitive five-vertex core into the mark. |

The mask conventions are the same as in the shell census: six outside vertices use lexicographic unordered-edge bits, one meaning forward, while the mark-mask bit at i means the marked vertex points to i. Subset DP directly verifies all four counts and the displayed boards' minimum backward-edge counts over all orders. The 1351 companion is 7(1+6·2^5), a different shell observer from the 791 companion.

The minimum backward-edge count of **any** realization of 113 is four. The [sparse compression theorem](gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md) implies that a putative realization with at most three backward arcs can be compressed to at most 6+floor(log2 113)=12 vertices by deleting singleton strong components. The exhaustive check tests every arc set of size 0–3 in the increasing order on 1–12 vertices: **104,831** boards, none with 113 paths. The 193 minimum is exactly two: zero backward arcs gives one path, while a single reversed edge spanning g interior vertices gives 1+2^g when g>0 (choose an odd subset for the unique odd-cycle family; g=0 is just a relabelling of a transitive tournament). Neither yields 193. The table does not claim a global cost minimum for the two companions.

## Sparse path counter

For a chosen word of backward edges in the order actually used, cutting the path there leaves increasing runs. Each jump anchors the maximum of one run and minimum of the next. Reusing a vertex in different runs is rejected. Every unused backward edge (a,b) forbids a,b being consecutive in the same increasing run. Use inclusion–exclusion: to impose that bad consecutive pair, assign both endpoints to one run and ban all vertices strictly between them from that run. Once these constraints are fixed, the remaining vertices independently choose which permissible run contains them. Multiply the number of choices and sum signed contributions. Increasing order makes each assignment determine a unique path. For fixed k this nominally uses only O_k(n) arithmetic operations, even if the number of vertices is large, in contrast with the subset DP; exact integer bit-cost depends on count size. Below, every sparse count through seven vertices (2,367 cases) also matches independent subset DP.

Node replay:

```js
function h(n, flips){
 const N=1<<n,d=new Int32Array(N*n),A=new Int32Array(n);
 for(let i=0;i<n;i++)A[i]=(N-1)^((1<<(i+1))-1);
 for(const [i,j] of flips){A[i]^=1<<j;A[j]^=1<<i;}
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let z=s;z;z&=z-1){
  const i=31-Math.clz32(z&-z),f=d[s*n+i];
  if(f) for(let v=A[i]&~s;v;v&=v-1){const b=v&-v,j=31-Math.clz32(b);d[(s|b)*n+j]+=f;}
 }
 return d.slice((N-1)*n).reduce((a,b)=>a+b);
}
function sparse(n,E){
 const k=E.length,U=(1<<k)-1;
 let H=0;
 function jumps(word,used){
  const m=word.length+1, lo=Array(m).fill(0),hi=Array(m).fill(n-1), f=Array(n).fill(-1),ban=Array(m).fill(0);
  function put(x,b){if(f[x]>=0&&f[x]!==b)return false;f[x]=b;return true;}
  for(let t=0;t<word.length;t++){
   const [a,b]=E[word[t]];
   if(!put(b,t)||!put(a,t+1))return;
   hi[t]=b;lo[t+1]=a;
  }
  if(lo.some((a,j)=>a>hi[j]))return;
  function ie(r,sign){
   if(!r){
    let w=1;
    for(let x=0;x<n;x++){
     if(f[x]>=0){const b=f[x];if(x<lo[b]||x>hi[b]||ban[b]>>x&1)return;continue;}
     let z=0;for(let b=0;b<m;b++)if(x>=lo[b]&&x<=hi[b]&&!(ban[b]>>x&1))z++;
     if(!z)return;w*=z;
    }
    H+=sign*w;return;
   }
   const bit=r&-r, i=31-Math.clz32(bit),rest=r^bit,[a,b]=E[i];
   ie(rest,sign);
   const x=f[a], y=f[b];
   for(let j=0;j<m;j++)if((x<0||x===j)&&(y<0||y===j)&&a>=lo[j]&&b<=hi[j]){
    const z=ban[j]; f[a]=f[b]=j;ban[j]|=((1<<b)-1)^((1<<(a+1))-1);
    ie(rest,-sign);
    f[a]=x;f[b]=y;ban[j]=z;
   }
  }
  ie(U^used,1);
 }
 function go(L,used){
  jumps(L,used);
  for(let i=0;i<k;i++)if(!(used>>i&1)){L.push(i);go(L,used|1<<i);L.pop();}
 }
 go([],0);return H;
}
function scan(n,k,visit){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 function go(j,L){if(L.length===k){visit(L);return;}
  for(let i=j;i<=E.length-k+L.length;i++){L.push(E[i]);go(i+1,L);L.pop();}
 }
 go(0,[]);
}
function shellFlips(mask,v,t){
 const E=[];let idx=0;
 for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)if(!(mask>>idx++&1))E.push([a,b]);
 for(let a=0;a<6;a++)if(v>>a&1)for(let b=6;b<6+t;b++)E.push([a,b]);
 return E;
}
function fano(n,E){
 const N=1<<n,A=Array(n).fill(0),d=Array(N).fill(Infinity);d[0]=0;
 for(let i=0;i<n;i++)A[i]=(N-1)^((1<<(i+1))-1);
 for(const [i,j] of E){A[i]^=1<<j;A[j]^=1<<i;}
 for(let s=1;s<N;s++)for(let z=s;z;z&=z-1){const b=z&-z,i=31-Math.clz32(b);let c=0;for(let t=A[i]&s;t;t&=t-1)c++;d[s]=Math.min(d[s],d[s^b]+c);}
 return d[N-1];
}
let audit=0,total=0,found=0;
for(let n=1;n<=12;n++)for(let k=0;k<=3;k++)scan(n,k,f=>{
 const a=sparse(n,f);total++;
 if(n<=7){audit++;if(a!==h(n,f))throw Error("audit");}
 if(a===113)found++;
});
if(audit!==2367 || total!==104831 || found)throw Error("sweep");
const cases=[
 [7,[[0,3],[0,5],[1,6],[2,5]],113,4],
 [9,shellFlips(16,26,3),791,6],
 [9,[[0,5],[2,8]],193,2],
 [11,shellFlips(344,8,5),1351,5]
];
for(const [n,f,H,K] of cases)if(h(n,f)!==H||fano(n,f)!==K)throw Error("witness");
for(const p of [113,193])for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("prime");
console.log(cases);

```
