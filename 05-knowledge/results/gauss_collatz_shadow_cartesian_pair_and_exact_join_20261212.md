# A single tournament phase switch can target all nine ordered negative Collatz shadows

December 12, 2026. This is about explicitly constructed positive Hamilton counts and their finite shortcut Collatz histories. It does not establish positive Collatz convergence, classify negative Collatz cycles, or complete the Chan–Pak spectrum.

[Hadamard's two-contact switch](https://github.com/eliottcassidy2000/math/commit/9903ebc071b04c87069f23bc2ed4547f6f5d3ce4) takes any nonempty block Q to two strong tournaments with counts

    77 P_2(Q) − 33 H(Q),   77 P_2(Q) − 31 H(Q).

Here P_2 is the ordered two-path-cover count, allowing an empty path, and H counts directed Hamilton paths; a single triangle reversal relates the two outputs. [Euclid evaluated the block of pure transitive width](https://github.com/eliottcassidy2000/math/commit/ee9eff1cf890592ec179dae81b07f4bbe526c65f): both strands shadow the negative 11-cycle. The same switch in fact reaches every ordered pair of the three explicit negative cycles containing −1, −5 and −17, after a small change of the substituted block. It can also force a width-independent synchronous collision of the two positive orbits.

## Exact multiplication in the block

If Q is the ordered sum of Q_1,…,Q_k (every edge between blocks points forward), any directed path visits the blocks in order, and its restriction to a block is one path or empty. The H and P_2 coordinates therefore multiply independently; concatenation of the first path slots and of the second path slots gives the exact inverse for P_2. Append a transitive padding block of width w and write h,p for the original H,P_2. The two outputs are

    N_−(w)=77p·2^w−33h,      N_+(w)=77p·2^w−31h.

For the generators let B_k be the transitive tournament of order k+2 with just the extreme arc reversed (k≥1). Apart from the one increasing Hamilton path, each path goes through the reversed extreme arc; choosing which interior vertices come before that arc determines the full path. Thus H(B_k)=2^k+1. In the two-path partition, if the extremes are separated every restriction is transitive; if in the same slot and there are j≥1 interior vertices in that slot, they contribute an extra 2^j choices. So

    P_2(B_k)=2^(k+2)+2·3^k−2.

For h=p=1 the unpadded factor can simply be omitted. All padded blocks are nonempty and Hadamard's outputs remain strong even when the inside supplied block is not strong.

## Nine ordered choices and optimal endpoint growth

Take the shortcut map T(x)=x/2 for x even, (3x+1)/2 for x odd. Put v=v₂(77p), A=77p/2^v odd, W=w+v. If c is −33h or −31h and a_t counts the odd steps of the orbit of c before time t, then

    T^t(A·2^W+c)=A·3^a_t·2^(W−t)+T^t(c),    0≤t≤W.

This follows by parity induction and W is the exact number of common branch steps: at t=W the leading term is odd. A cycle of length L with o odd steps yields exit growth Θ(N^α) with α=o log₂(3)/L; along each residue of W modulo L, the height minus the negative cycle offset multiplies by 3^o when W grows by L. The three explicit cycles have (L,o)=(1,1),(3,2),(11,7) respectively.

| h | factors H(B_k) | cycle of lower count | cycle of upper count | negative transient lengths |
|---:|:---|---:|---:|:---|
| 1 | empty | −17 | −17 | 7, 3 |
| 3 | 3 | −17 | −5 | 3, 10 |
| 5 | 5 | −17 | −1 | 22, 12 |
| 9 | 9 | −5 | −17 | 18, 14 |
| 27 | 3·3·3 | −5 | −5 | 18, 48 |
| 33 | 33 | −1 | −5 | 37, 23 |
| 75 | 3·5·5 | −1 | −1 | 16, 27 |
| 257 | 257 | −1 | −17 | 78, 54 |
| 375 | 3·5·5·5 | −5 | −1 | 80, 42 |

The finite cycle entries are verified by exact iteration below. With distinct cycles the endpoint order can either preserve or reverse the starting order, by a power of N. For h=75 both strands attain the largest possible endpoint exponent log₂(3) on this horizon: T^W(N)+1≤(3/2)^W(N+1), and W=log₂ N+O(1). This maximum concerns a finite logarithmic time window, not stopping time.

## Exact positive merge at step 23

Use the six-vertex source with outgoing masks (48,41,3,5,14,28), low bit vertex zero. It has (H,P_2)=(43,424). With transitive padding and the same phase switch both strong outputs have counts

    32648·2^w−1419,      32648·2^w−1333.

The corresponding negative orbits first agree both in state and prior odd-step count at t=23: state −28, past odd count 11. Thus for every w≥20 the two positive orbits first agree **at the same step 23**, at

    4081·3^11·2^(w−20)−28.

For minimality in synchronous time, before step 23 if the past odd counts differ, the absolute difference in the growing terms is at least 4081, while the negative offsets differ by at most 1982. If the past odd counts are equal, direct iteration shows the offsets differ until step 23. This is a family of fixed-gap 86 counts whose future orbits agree after a fixed number of steps; no claim is made about an earlier unequal-time intersection.

## Exact replay

The code tests the generator formulas by a subset Hamilton DP, 9,150 shadow identities and parity comparisons, and 81 positive synchronous joins.

```js
function counts(M){
 let n=M.length,N=1<<n,d=new Int32Array(n*N),H=new Int32Array(N);H[0]=1;
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let S=1;S<N;S++)for(let i=0;i<n;i++){let c=d[S*n+i];if(!c)continue;H[S]+=c;let b=M[i]&~S;for(;b;b&=b-1){let x=b&-b,j=31-Math.clz32(x);d[(S|x)*n+j]+=c;}}
 let P=0;for(let S=0;S<N;S++)P+=H[S]*H[N-1-S];return [H[N-1],P];
}

const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
function trace(x,L){
 const a=[];let q=0;for(let t=0;t<=L;t++){a.push([x,q]);if(x%2n)q++;x=T(x);}return a;
}
function B(k){const n=k+2,A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(!i&&j===n-1)A[j]|=1<<i;else A[i]|=1<<j;}return A;}
const table=[
 [1,[],17,17,7,3],
 [3,[1],17,5,3,10],
 [5,[2],17,1,22,12],
 [9,[3],5,17,18,14],
 [27,[1,1,1],5,5,18,48],
 [33,[5],1,5,37,23],
 [75,[1,2,2],1,1,16,27],
 [257,[8],1,17,78,54],
 [375,[1,2,2,2],5,1,80,42]
];
const cyc={1:[1,1],5:[3,2],17:[11,7]};let checks=0;
for(let k=1;k<=8;k++){let [h,p]=counts(B(k));if(h!==2**k+1||p!==2**(k+2)+2*3**k-2)throw Error("core factor");}
for(const [h,ks,cl,cr,l,r] of table){
 let f=1,p=1n;for(let k of ks){f*=2**k+1;p*=BigInt(2**(k+2)+2*3**k-2);}if(f!==h)throw Error("source h");
 let A=77n*p,v=0;while(!(A%2n))A/=2n,v++;
 for(const [j,c,e] of [[33,cl,l],[31,cr,r]]){
  const C=-BigInt(j*h),[L,M]=cyc[c],s=trace(C,150);
  const seg=s.slice(e,e+L).map(x=>Number(-x[0]));if(Math.min(...seg)!==c||s[e+L][0]!==s[e][0]||s[e+L][1]-s[e][1]!==M)throw Error("eventual cycle");
  for(const w of [100,137,251]){const W=w+v, N=(A<<BigInt(W))+C,ns=trace(N,W),os=trace(C,W);
   for(let t=0;t<=W;t++){if(ns[t][0]!==A*3n**BigInt(os[t][1])*2n**BigInt(W-t)+os[t][0])throw Error("shadow");
    if(Boolean((ns[t][0]-os[t][0])%2n)!==(t===W))throw Error("exact parity");checks++;}
  }
 }
}
const M=[48,41,3,5,14,28];if(counts(M).join()!=="43,424")throw Error("joining source");
const xs=trace(-1419n,23),ys=trace(-1333n,23);
for(let t=0;t<23;t++)if(xs[t][0]===ys[t][0]&&xs[t][1]===ys[t][1])throw Error("earlier join");
if(xs[23].join()!=="-28,11"||ys[23].join()!=="-28,11")throw Error("merge");
let max=0n;for(let t=0;t<=23;t++){let d=xs[t][0]-ys[t][0];if(d<0n)d=-d;if(d>max)max=d;}
if(max!==1982n)throw Error("gap");
for(let w=20;w<=100;w++){const a=trace(32648n*2n**BigInt(w)-1419n,23),b=trace(32648n*2n**BigInt(w)-1333n,23);
 for(let t=0;t<=23;t++)if((a[t][0]===b[t][0])!==(t===23))throw Error("positive join");}
console.log({checks,joins:81});
```
