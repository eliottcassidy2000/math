# Exact normalized birth-time moments near dyadic Rule 150 widths

Choose a word uniformly among those that ever occur in a moving width-n window of the Rule 150 singleton, and let T be its first birth row. Along each of **n=2^k, 2^k+1, 2^k+2**, the limits are identical:

    E[T/n] → 306/469
    E[(T/n)²] → 131927/225120
    Var(T/n) → 16928483/105581280.

Thus the average first sighting is about 0.65245 times the width and the scale of fluctuations stays linear. The limiting moments agree even though the last birth at width 2^k+2 is asymptotically twice the width, whereas at widths 2^k and 2^k+1 it is about 1.5 times the width. This extends the [sharp cutoff and cumulative chart counts](https://github.com/eliottcassidy2000/math/blob/99c14b33379c6342c0f2dfd5415157099d3d5ef2/research/hadamard-rule150-sharp-all-width-horizontal-word-cutoff.md) and [the last-cohort law](https://github.com/eliottcassidy2000/math/blob/33efeb87d85ce57daf7bd97af1227a54c4f8991d/research/rule150-number-of-last-born-spatial-words.md). No full limiting distribution is claimed.

## Lift the whole birth polynomial, not just the last time

Let P_n(z)=Σ z^T over all such words. For n≥6 use the four chart lengths m=floor(n/2), a=ceil(n/2), b=m+1, c=a+1. The even charts contribute P_m(z²)+P_a(z²) and the odd charts z(P_b(z²)+P_c(z²)). The overlap correction is 1+4z+Σ z^j over the three odd-template double-birth rows j. Indeed the cumulative discrepancy between chart sums and distinct words is 1 at row zero, 5 thereafter until any double birth, and increases by one at each double birth. A duplicate must be removed at the **later** of its two appearances. This is an equality in the polynomial ring, not an estimate.

At width 2^k+i, i=0,1,2, all four source widths have offsets in {0,1,2} at the previous level. Write M=2^(k−1). The three double-birth rows at offset zero are 3M−1, 3M−1 and 2M−1: the expensive phase at width M+1 appears under two distinct parent labels. At offset one or two, all three rows are 4M−1. These clocks follow from the published phase table.

Let N,S,Q be respectively the count, sum of births, and sum of squared births, written as column vectors in the three offsets. At k=2 they are (14,25,36), (17,50,91), and (39,166,381). Put

    A = [[2,2,0],[1,2,1],[0,2,2]],
    O = [[0,2,0],[0,1,1],[0,0,2]].

Then, with primed vectors at the preceding level,

    N = A N' − 8·1
    S = 2 A S' + O N' − (8M+1,12M+1,12M+1)
    Q = 4 A Q' + 4 O S' + O N'
        − (22M²−16M+7,48M²−24M+7,48M²−24M+7).

This also gives exact finite moments in O(log n) arithmetic steps on these three width rays.

## Extract the limits

The dominant left eigenvector of A is π=(1,2,1)/4, with eigenvalues 4,2,0. Use j=k−2 and decompose a vector as (a−b+c,a−c,a+b+c), so a is its π coordinate. For the counts a_N(j)=(67/3)4^j+8/3 and b_N(j)=11·2^j. The two needed first-moment recurrences are

    a_S(j) = 8 a_S(j−1) + (134/3)4^(j−1) − 33·2^(j−1) + 13/3
    b_S(j) = 4 b_S(j−1) + 3·2^(j−1),

starting at 52 and 37. Hence a_S(j)/8^j→408/7 by a geometric sum. For the second moment,

    a_Q(j) = 16 a_Q(j−1) + 8a_S(j−1)+4b_S(j−1)
             − (1858/3)4^(j−1)+99·2^(j−1)−5/3,

starting at 188. Sum after dividing by 16^j, or evaluate the first-moment generating functions at 1/16, obtaining a_Q(j)/16^j→131927/630. The other eigenmodes are negligible: for S their recurrences have eigenvalues 4 and 0 with forcing O(4^j), and for Q they have eigenvalues 8 and 0 with forcing O(8^j). Counts have the displayed lower-order deviation. Finally n/(4·2^j)→1. Dividing by the count and the appropriate power of width gives the asserted limits.

Archive connections: [one-update de Bruijn probes](https://github.com/eliottcassidy2000/math/blob/7834b2403a865875578cc5e84c01de4b35b19655/research/wolfram-arbitrary-alphabet-shortest-probe-count.md) count address exposure instead of only the existence of a probe; [the Rule 210 weighted fold](https://github.com/eliottcassidy2000/math/blob/5356c1818aeb6ad6350eb40c0e4fd038985b91a6/research/rule210-frozen-carrier-arbitrary-run-weight-enumerator.md) suggests retaining a weight enumerator rather than optimizing a single cost; [whole Rule 150 language lag densities](https://github.com/eliottcassidy2000/math/blob/b3d8972d9b2887c05c6df679d95487e16a8d3b2d/research/rule150-whole-language-periods-and-exact-lag-densities.md) distinguish a time-sampled distribution from the uniform distribution over words used here. None of these additive controls establishes a stationary Rule 30 result.

## Replay

Direct orbit enumeration checks all three recurrences through widths 64, 65 and 66; rational arithmetic evaluates the limits.

~~~js

function counts150(N,T){let v=Array.from({length:N+1},()=>new Map()),p=1n;for(let t=0;t<=T;t++){for(let n=1;n<=N;n++){
 let q=p<<BigInt(n),m=(1n<<BigInt(n))-1n, S=v[n];for(let j=0;j<2*t+2*n;j++,q>>=1n){let z=q&m;if(!S.has(z))S.set(z,t)}
}p^=(p<<1n)^(p<<2n)}return v}

const base=[[14,17,39],[25,50,166],[36,91,381]];
function moments(K){
 let p=base;
 for(let k=3;k<=K;k++){
  const M=2**(k-1);
  p=[0,1,2].map(j=>{
   const a=j>>1,b=j-a, ar=[a,b,a+1,b+1];
   const N=ar.reduce((z,i)=>z+p[i][0],0)-8,
    S=2*ar.reduce((z,i)=>z+p[i][1],0)+p[a+1][0]+p[b+1][0]-(j?12:8)*M-1,
    Q=4*ar.reduce((z,i)=>z+p[i][2],0)+4*(p[a+1][1]+p[b+1][1])+p[a+1][0]+p[b+1][0]-(j?48:22)*M*M+(j?24:16)*M-7;
   return [N,S,Q];
  });
 }
 return p;
}
const g0=counts150(66,180);
for(let k=2;k<=6;k++)for(let j=0;j<=2;j++){
 const n=2**k+j,r=[...g0[n].values()].reduce((r,t)=>[r[0]+1,r[1]+t,r[2]+t*t],[0,0,0]);
 if(String(r)!==String(moments(k)[j]))throw Error("bad moments "+n);
}

function gcd(a,b){while(b){[a,b]=[b,a%b];}return a<0n?-a:a;}
function Q(n,d=1){n=BigInt(n);d=BigInt(d);let g=gcd(n,d);if(d<0n)g=-g;return [n/g,d/g];}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sub=(a,b)=>add(a,mul(Q(-1),b)),fmt=x=>x.join("/");
const x=Q(1,16), g=a=>div(Q(1),sub(Q(1),mul(Q(a),x)));
const comb=(l)=>l.reduce(add,Q(0));
const As=mul(g(8),add(Q(52),mul(x,comb([mul(Q(134,3),g(4)),mul(Q(-33),g(2)),mul(Q(13,3),g(1))]))));
const Bs=mul(g(4),add(Q(37),mul(mul(Q(3),x),g(2))));
const Qlim=add(Q(188),mul(x,comb([mul(Q(8),As),mul(Q(4),Bs),mul(Q(-1858,3),g(4)),mul(Q(99),g(2)),mul(Q(-5,3),g(1))])));
const e1=Q(306,469),e2=div(Qlim,Q(1072,3)),variance=sub(e2,mul(e1,e1));
console.log([e1,e2,variance].map(fmt));~~~
