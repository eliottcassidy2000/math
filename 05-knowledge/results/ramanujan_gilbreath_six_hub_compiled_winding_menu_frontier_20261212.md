# Complete compiled-bank frontier for the 33-site burst on the six-hub board

Use [Littlewood's six-hub phase code](https://github.com/eliottcassidy2000/math/commit/135f521d4cb0e3d51aab6d5c4eca6c0ac20a241e), with eight segments of m=4 columns and L=32 sites per lane. The reader learns the position of a cyclic burst of length L+1, then chooses from a menu of at most K precompiled banks. Require all three sector bits recoverable in the presence of one wrong read, so the needed distance is three. **The exact maximum bank size to budget, minimized over menus, is**
```
B(1)=128;
B(K)=60+2 ceil(64/K) for 2≤K≤63;
B(K)=56 for K≥64.
```
Examples: 124 with two banks, 104 with three, 92 with four, 76 with eight, 68 with sixteen, and 64 with thirty-two through sixty-three. The 56-probe adaptive floor needs all 64 distinct start classes in the menu. This is for the six-hub successor code and all sector bits, not the old one-bit winding code or the narrower row-89 read.

## Why the distance condition is a single mask intersection

The damaged route (which contains the doubly-hit column) has upper capacity 1, and the other routes have upper capacity 2. Distance is the sum of the two smallest route capacities. Thus distance three is possible if and only if **every surviving segment** retains price one; failing even one lowers the distance to at most two. In particular the required condition for this margin depends on which segment is killed, not on the pairing of segments into routes.

As unpaired reads are useless, start from 64 complete pairs. Collapse burst starts modulo 2L=64. If a pair is omitted, index it by the position h of its *other* pair in the same column (the pair that would have to survive). It has two ways to be harmless: t≡h mod eight, when the whole segment is already killed, or 1≤(t−h mod 2L)≤L−1, when the other pair survives. This gives one literal 64-bit acceptance mask for each possible omitted pair. The whole bank succeeds on the intersection of its omission masks, even if both pairs of one column are omitted (then only the killed segment clause can pass).

## Exhaustion and matching placements

Enumerate these intersections starting from the all-one mask. At each step either keep the pair or intersect with its omission mask, increasing the omission count by one. For a repeated success mask retain only the greatest omission count, since later intersections depend only on the mask. Empty masks may be dropped. The final table has **35,209 nonempty masks** and gives the following extrema D(h), the maximum omissions of a bank successful at at least h starts:
```
D(1)=36; D(h)=34−h for 2≤h≤32; D(64)=0.
```
The checked values are a finite exact certificate, not a fit or a heuristic. Any K-bank cover has some bank successful at at least ceil(64/K) starts, so this is a lower bound on how small all banks can be.

For 2≤K≤63 set h=ceil(64/K) and omit a=L+2−h consecutive pairs indexed by 0,...,a−1. The success interval contains all starts from a−1 through L: interior starts preserve the other pair for each omission; at the boundary a−1 or L, the sole exception is in the killed segment. The interval has exactly h starts. Translate the construction to cover the circle by K intervals. For K≥64 the known adaptive banks, one at each start, attain the floor. This proves all rows, not just the three-bank point.

## The interval branch is not universal in the lane length

The same formula with L substituted works in the checked instances m=1 through 5. It need not persist: for any m≥8, take two starts 0 and 8 in the same killed residue. The permissible omission marks include all 2m on that residue, along with the ordinary interval intersection of length L−9, which already contains m−2 of them. Thus L+m−7 marks can be omitted. In each residue class modulo eight, partition the 2m starts into adjacent pairs spaced by eight, and use translated banks for those pairs. The menu has L banks of size 2L−2m+14 < 2L, beating the naive extrapolation at K=L. The optimal larger-m frontier is not claimed.

## Replay

```js
function mk(m,g){
 const L=m*g,N=2*L,B=Array.from({length:N},(_,i)=>1n<<BigInt(i)), ALL=(1n<<BigInt(N))-1n;
 const ones=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 const masks=B.map((_,h)=>B.reduce((r,b,t)=>{const z=(t-h+N)%N;return (t%g===h%g||(z>0&&z<L))?r|b:r;},0n));
 function dp(k){
  const R=new Map([[ALL,0]]);
  for(const A of masks){
   for(const [s,w] of [...R]){
    const q=s&A;if((R.get(q)??-1)>=w+1||ones(q)<k)continue;R.set(q,w+1);
   }
  }
  let max=0;const hist={};
  for(const [mask,a] of R){if(a>max)max=a;hist[a]=(hist[a]??0)+1;}
  return {R,max,hist};
 }
 function consecutive(a){let top=0;const hist={};for(let s=0;s<N;s++){
  let v=ALL;for(let k=0;k<a;k++)v&=masks[(s+k)%N];
  const d=ones(v);top=Math.max(top,d);hist[d]=(hist[d]??0)+1;
 }return {top,hist};}
 return {dp,consecutive,N,L,ALL,masks,ones};
}

for(const m of [1,2,3,4,5]){
 const x=mk(m,8),{R}=x.dp(1),D=Array(x.N+1).fill(-1);
 for(const [S,k] of R) D[x.ones(S)]=Math.max(D[x.ones(S)],k);
 for(let j=x.N-1;j>=1;j--) D[j]=Math.max(D[j],D[j+1]);
 if(m===4&&(R.size!==35209||D[x.N]!==0))throw Error("literal quotient");
 if(D[1]!==9*m)throw Error("one phase");
 for(let h=2;h<=x.L;h++)if(D[h]!==x.L+2-h)throw Error("frontier");
 for(let h=2;h<=x.L;h++){
  const a=x.L+2-h;
  let S=x.ALL;for(let z=0;z<a;z++)S&=x.masks[z];
  let A=0n;for(let t=a-1;t<=x.L;t++)A|=1n<<BigInt(t);
  if((A&S)!==A||x.ones(S)!==h)throw Error("interval bank");
 }
}
// The small-m formula need not hold at larger m.
for(let m=8;m<=12;m++){
 const x=mk(m,8),S=1n|(1n<<8n);
 if(x.masks.filter(M=>(M&S)===S).length!==x.L+m-7)throw Error("same residue pair");
}

```
