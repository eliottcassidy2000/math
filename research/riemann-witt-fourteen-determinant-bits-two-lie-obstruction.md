# Fourteen native determinant bits need nine extra parity checks against two lies

The [eight-bit feedback result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a02b20ee2eed4d8253c764c71e94de0ff4ee45d9/sources/split-witt-eight-determinant-bits-two-lie-feedback.md) and the [nine-through-thirteen-bit threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fe0fceda5f8f721a3c00aae145e25bdae56889fd/sources/split-witt-determinant-two-lie-dimension-and-first-parity.md) leave a sharp boundary at fourteen. **The optimum at fourteen is nine fresh checks.** Eight pass the plain transcript bound (254 available lie paths against 256 leaves), but fail on the second parity question. The failure is the elementary obstruction that 21 is not a sum of two integer squares.

## Analytic lower bound

Translate the native transcript to zero. A candidate x of weight j has spent j lies and has W_r(j)=∑_(i=0)^(2−j) binom(r,i) legal continuations with r binary questions remaining, with W_r(j)=0 when j>2. Different paths for the same x correspond to different lie positions even for adaptive questions.

Suppose eight extra checks suffice and the first parity has weight k. The aggregate transcript volume is 254. After that check the volume of each branch must be at most 128. Write t=14−2k. The difference between the volumes of answers zero and one is
```
21 + 7t + (t²−14)/2 = 14+7t+t²/2.
```
Indeed the respective differences of continuation counts for native weights 0,1,2 are 21,7,1. The absolute branch imbalance must be at most two. For t even, this forces t=−2 or −12 (k=8 or 13), with imbalance +2, so the zero branch is saturated at 128 leaves.

On that branch the first parity's support separates the fourteen coordinates into two groups. For any second parity let X and Y be the signed coordinate sums in those groups: +1 for an unqueried coordinate, −1 for a queried one. The surviving candidates are zero (spent 0), the units within the first support (spent 2), the units outside it (spent 1), and the pairs lying within one group (spent 2). The second branch imbalance is therefore
```
15 + X + 6Y + (X²+Y²−14)/2
  = ((X+1)²+(Y+6)²−21)/2.
```
A saturated branch requires this to vanish. Two squares summing to 21 would both be divisible by three (reduce modulo three), and then their sum would be divisible by nine. Contradiction. Thus eight extras are impossible even with adaptive choices of parities.

## Nine-check constructive replay

The initial parity is mask 511. The recursion below gives and independently checks a deterministic strategy. Coordinates with the same incidence history across the already-asked masks can be permuted without changing the state, so it suffices to try each possible number chosen from each class. Quotienting by a complement of the answer only removes duplicate partitions. Arithmetic supplies a fresh auxiliary prime for any desired parity by the determinant squareclass argument in the linked eight-bit proof.
```js
const n=14,max=1<<n,par=new Uint8Array(max),wt=new Uint8Array(max),A=[];
for(let x=0;x<max;x++){
 if(x){par[x]=1^par[x&(x-1)];wt[x]=wt[x&(x-1)]+1;}
 if(wt[x]<=2)A.push(3*x+wt[x]);
}
const W=Array.from({length:10},(_,r)=>[1+r+r*(r-1)/2,1+r,1]),memo=new Map();
function go(a,r,cs){
 if(a.length<=1)return 0;if(!r)return -1;
 const sum=a.reduce((s,z)=>s+W[r][z%3],0);if(sum>2**r)return -1;
 const key=r+":"+a.join(",");if(memo.has(key))return memo.get(key);
 const ops=[],seen=new Set(),w=W[r-1],xs=a.map(z=>z/3|0),js=a.map(z=>z%3);
 function walk(i,m){
  if(i<cs.length){for(let q=0,j=cs[i];;){walk(i+1,m|q);if(!j)break;const b=j&-j;q|=b;j^=b;}return;}
  if(!m)return;
  let y=0,k="",u=par[m&xs[0]];
  for(let i=0;i<xs.length;i++){const b=par[m&xs[i]]^u,j=js[i];y+=b?w[j]:w[j+1]??0;k+=b;}
  if(Math.max(y,sum-y)>2**(r-1)||seen.has(k))return;
  seen.add(k);ops.push([m,y]);
 }
 walk(0,0);ops.sort((a,b)=>Math.abs(2*a[1]-sum)-Math.abs(2*b[1]-sum));
 for(const [m] of ops){
  const p=[],q=[],cc=cs.flatMap(c=>[c&m,c&~m].filter(Boolean));
  for(let z of a){const [u,v]=par[m&(z/3|0)]?[q,p]:[p,q];u.push(z);if(z%3<2)v.push(z+1);}
  const [x,y]=p.length<q.length?[q,p]:[p,q];
  if(go(x,r-1,cc)>=0&&go(y,r-1,cc)>=0){memo.set(key,m);return m;}
 }
 memo.set(key,-1);return -1;
}
if(go(A,9,[max-1])!==511)throw Error("strategy");
```

The sum-of-two-squares veto is on a parity partition, not on the possible determinant integers themselves. It distinguishes an arithmetic obstruction to exact balancing from the usual aggregate volume test. This decodes the determinant squareclass only, not the marked local frames.
