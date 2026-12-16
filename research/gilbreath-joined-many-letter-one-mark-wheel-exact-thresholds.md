# Exact joined thresholds for many distinct one-mark wheel letters

The [two-letter joined test](https://github.com/eliottcassidy2000/math/blob/f8deac450a55ad26262194476d61dd30064a00f3/research/gilbreath-pascal-wheel-one-mark-joined-blocks-exact.md) has a many-letter extension. Fix a prime p, a period R≥4, N≥2 repeats per block, one marked gap in the same position in every period, and filler normalized to 1. Join b blocks, each using a different marked gap residue, into one continuous residue walk with one start. Put Q=p−R and suppose 1≤Q≤(p+1)/2.

- For **b=2h** distinct letters the exact condition is **Q≥1+max((N−1)h, N(h−1))**.
- For **b=2h+1** distinct letters and **N≥h+1**, the exact condition is **Q≥Nh+1**.

For example two, three, four, and five distinct joined letters need, respectively, Q≥N, N+1, 2N−1, 2N+1 (for five take N≥3). This is different from using three blocks A,B,A, which only uses two distinct letters, and from independently restarting each block.

## Why the walk has no modular jumps

Translate all labels so that the residue to be avoided is zero. At every internal period boundary, including a seam between blocks, the preceding trailing filler and following leading filler give R consecutive visited labels. The allowed boundary centers consequently form one interval of Q consecutive residues. Lift each internal center to that interval. Since 2(Q−1)<p, a fixed return residue has at most one signed integer representative in [−(Q−1),Q−1]. Thus all consecutive lifted centers within a block move by the same signed step; the modular return cannot wrap within this interval.

The first and last blocks each contribute N internal centers, while every middle block contributes N+1. Among 2h distinct signed returns at least one has magnitude h or larger. Among the 2h−2 middle returns at least one has magnitude h−1 or larger when h≥2; the h=1 version of the second bound is just zero. These force both even-case inequalities.

For 2h+1 letters, suppose Q≤Nh and N≥h+1. Even the end blocks have |return|≤floor((Q−1)/(N−1))≤h. Distinctness therefore forces the complete set −h,−h+1,…,h, with total return zero. The outer endpoints of the whole joined walk coincide. The leading filler at the start and trailing filler at the end now give a **full** border at that common endpoint, so it must also lie in the allowed interval. Now every block has N steps between allowed centers, including the one with return h. It requires Q≥Nh+1, a contradiction.

## Constructions

Put the mark first in every period. In the even case use the ordered returns +h, followed by the pairs (−d,+d) for d=1,…,h−1, then 0. The internal centers stay between M=min(h,N) and hN. The full filler-border union stays in [M−R+1,hN]; the last partial border is contained in it. The initial position 0 is in that interval: the even threshold implies R≥Q−1≥max((N−1)h,N(h−1)), hence R≥M+1 except the cases with M≤2 where R≥4 suffices. The interval has length R+hN−M=R+max((N−1)h,N(h−1))≤p−1.

For the odd case append −h. Every center, including both endpoints, lies in [0,hN]; the visited interval is contained in [−R+1,hN], of length R+hN≤p−1. In each case translate the starting address once to make an omitted residue zero. A return δ is implemented by marked gap δ−(R−1) modulo p, and these can be lifted to positive even gaps. No prime realization is claimed.

## Replay

The 850 checks below compare the thresholds with a direct search of the physical joined walks, including mark position, starting residue, and the actual endpoint of each block.
```js
const OUT=console.log;
const md=(x,p)=>(x%p+p)%p;
function survives(p,R,N,rs,j){
 let x=0,seen=new Set([0]);
 for(let t of rs){for(let i=0;i<R*N;i++){x=md(x+(i%R===j?t-R+1:1),p);seen.add(x);}}
 return seen.size<p;
}
function brute(p,R,N,k){
 const Q=p-R,out=Math.floor((Q-1)/(N-1)),ins=Math.floor((Q-1)/N);
 if(2*out+1<k||2*ins+1<k-2)return false;
 for(let j=0;j<R;j++){
  let jump=[];
  for(let t=-out;t<=out;t++){
   let mask=0n;
   for(let s=1;s<p;s++){let x=s,ok=true;for(let i=0;i<R*N;i++){x=md(x+(i%R===j?t-R+1:1),p);if(!x){ok=false;break;}}
    if(ok)mask|=1n<<BigInt(s);
   }
   jump[t+out]=mask;
  }
  const S=new Set();
  function dfs(n,x,used){
   if(n===k)return true;const key=n+":"+x+":"+used;if(S.has(key))return false;
   const lim=n===0||n===k-1?out:ins;
   for(let t=-lim;t<=lim;t++){const b=1n<<BigInt(t+out);if(!(used&b)&&(jump[t+out]&(1n<<BigInt(x)))&&dfs(n+1,md(x+N*t,p),used|b))return true;}
   S.add(key);return false;
  }
  for(let x=1;x<p;x++)if(dfs(0,x,0n))return true;
 }return false;
}
function make(h,odd){const a=[h];for(let d=1;d<h;d++)a.push(-d,d);a.push(0);if(odd)a.push(-h);return a;}
let n=0;const leak=[];
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61])for(let R=4;R<p;R*=2){
 const Q=p-R;if(2*(Q-1)>=p)continue;
 for(let N=2;N<=7;N++)for(let h=1;h<=5;h++)for(const odd of [0,1]){
  if(odd&&N<h+1)continue;
  const bound=odd?h*N+1:Math.max((N-1)*h,N*(h-1))+1;
  const want=Q>=bound;
  if(want&&!survives(p,R,N,make(h,odd),0))throw Error("construction");
  const got=brute(p,R,N,2*h+odd);if(got!==want)throw Error(JSON.stringify({p,R,N,h,odd,bound,want,got}));
  n++;
 }
}
OUT(n);
```
