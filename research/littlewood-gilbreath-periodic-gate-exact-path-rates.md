# Exact rates for compulsory visits in periodic Gilbreath gate lanes

The [periodic cooling criterion](./gilbreath-periodic-binary-gates-uniform-cooling-criterion.md) bounds the waiting time for the maximum to lose one unit. The [cumulative gate bound](./littlewood-gilbreath-binary-lane-gate-cost-and-persistent-spike.md) instead charges each backwards path. Here are exact asymptotic path charges, not assumed sharp cooling rates for integers.

Let a spatial gate word have odd period q and begin on a nonzero even-weight XOR orbit. The XOR map is invertible on the even subspace (its only kernel words on the full space are constants, and the all-one word has odd weight). Let τ be this orbit's time period. Compress τ double steps to a q-vertex directed graph: W_ab is the least number of gates seen by a forward path starting in residue a and ending in residue b. A parent at i can contribute at i or i−1, and the cost at a child h is the old binary bit at h+1. Repeat W each period.

Let ρ be the minimum cycle mean of W divided by τ. The minimum total gate count among length-T paths, divided by T, tends to ρ: remove completed cycles from a minimum-cost walk to get a bounded residual, and follow a minimum-mean cycle repeatedly for the matching upper limit. The same slope holds for any specified final residue because the compressed graph is strongly connected: every period permits a net shift of zero or −1. A finite-time proof uses any potential u with W_ab≥ρτ+u_b−u_a; K consecutive complete periods then force at least ρτK−(max u−min u) visits. Combining this with the integer height bound gives a certificate uniform in the number and arrangement of the odd-lane peaks.

| Space period q | Exact visit rates (number of rotation/time classes) |
| ---: | --- |
| 3 | 1/2 (1) |
| 5 | 1/3 (1) |
| 7 | 2/7 (1), 1/3 (2) |
| 9 | 1/7 (1), 2/7 (3), 1/2 (1) |
| 11 | 6/31 (1), 7/31 (2) |
| 13 | 13/63 (3), 2/9 (2) |

In every listed period a gate initialized by two neighboring ones attains the smallest rate. In particular q=9 cools more slowly in this bound than q=11, and the smallest q=7 rate is 2/7 rather than the 1/6 obtained from spacing consecutive losses using only the bound on a zero run. Rotations and advancing the temporal clock do not change the asymptotic rate, because connecting phases costs only a bounded number of steps. A nonconstant odd-weight initial word enters a nonzero even orbit after one step and therefore has the same asymptotic calculation after that transient. No arithmetic statement about actual prime signs is used.

The replay proposes a rational rate and then independently certifies it: after subtracting that mean, shortest labels from the supersource stabilize (so there is no negative cycle), and a zero-cost closed path of length at most q is explicitly checked. Impossible arcs use the 10^6 sentinel, too large to participate in a zero or negative closed walk of length at most q at these tested sizes.

```js
const qscan=q=>{const mask=(1<<q)-1,D=x=>(x^((x>>1)+((x&1)<<(q-1))))&mask;
function period(x){const a=[x];let t=D(x);while(t!==x){a.push(t);t=D(t);}return a;}
function rate(a){const tau=a.length;let W=Array.from({length:q},(_,i)=>{let z=Array(q).fill(1e6);z[i]=0;for(let t=0;t<tau;t++){let w=z.map((v,h)=>Math.min(v,z[(h+1)%q])+((a[t]>>((h+1)%q))&1));z=w;}return z;});
let L=[Array(q).fill(0)];for(let i=1;i<=q;i++)L.push(Array.from({length:q},(_,h)=>Math.min(...W.map((w,j)=>L[i-1][j]+w[h]))));
let num=1,den=1;for(let h=0;h<q;h++){let n=0,d=1;for(let k=0;k<q;k++){let a=L[q][h]-L[k][h],b=tau*(q-k);if(a*d>n*b){n=a;d=b;}}if(n*den<num*d){num=n;den=d;}}const B=W.map(row=>row.map(w=>den*w-num*tau));let u=Array(q).fill(0),v;
for(let j=0;j<q;j++){v=Array.from({length:q},(_,h)=>Math.min(u[h],...B.map((row,i)=>u[i]+row[h])));if(j===q-1&&v.some((x,i)=>x!==u[i]))throw Error("negative cycle");u=v;}
let zero=false;for(let a=0;a<q;a++){let Z=Array(q).fill(1e9);Z[a]=0;for(let k=1;k<=q;k++){Z=Array.from({length:q},(_,h)=>Math.min(...B.map((row,i)=>Z[i]+row[h])));if(Z[a]===0)zero=true;}}if(!zero)throw Error("no zero cycle");
return [num,den];}
const done=new Set, H={};let min=[1,1],wit=null;for(let x=1;x<=mask;x++){if((x.toString(2).match(/1/g)||[]).length%2||done.has(x))continue;let a=period(x);for(let y of a)for(let i=0;i<q;i++){done.add(y);y=((y>>1)+((y&1)<<(q-1)))&mask;}
let [n,d]=rate(a);let g=(n,d)=>d?g(d,n%d):n,t=g(n,d), k=(n/t)+"/"+(d/t);H[k]=(H[k]||0)+1;
if(n*min[1]<min[0]*d){min=[n,d];wit={x,tau:a.length,rate:k};}}
return {q,H,wit};}
console.log(JSON.stringify([3,5,7,9,11,13].map(qscan)));
```
