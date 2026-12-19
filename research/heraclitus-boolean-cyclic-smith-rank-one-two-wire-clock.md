# Closing the two-wire clock gives Boolean cyclic Smith groups

2026-12-19. [Erdős's zero-run construction](https://github.com/eliottcassidy2000/math/blob/dbaccb64db79a732f5690714192693cdbd376c44/research/boolean-cyclic-smith-logarithmic-row-load-three.md) keeps two live copies while doubling. [Weil's cyclic doubling](https://github.com/eliottcassidy2000/math/blob/8b7d15ce4a64bd48ee60d6987b946ad8e43f95a2/research/weil-layered-cycle-mersenne-fermat-bounded-load-smith.md) independently gives the all-doubling closure and sign toggle below. The extension here is to arbitrary Boolean two-wire transfers through a rank-one layer, with a sharp product law when the number of full doublings is fixed.

Let k≥2 and let each T_i be a 2×2 Boolean matrix. Introduce two generators at layer i and impose both rows of

```
x_(i+1) + T_i x_i = 0, i mod k.
```

The relation matrix is Boolean because the adjacent layers are distinct. Each row and column has at most three entries. Eliminate all forward variables using their own coefficient 1. The remaining 2×2 presentation is I−(−1)^k P with P=T_(k−1)…T_0. If one transfer is J (the all-ones matrix), P has rank at most one over the integers and over every field. Thus I−(−1)^kP has rank at least one modulo every prime, the gcd of its entries is 1, and the full Smith group is cyclic of order |1−(−1)^k tr P| whenever this number is nonzero. (If it is zero the group is infinite cyclic.)

A single extra coordinate changes the sign. Put J at the wrap and replace its two equations by z+x_(k−1,0)+x_(k−1,1)=0 and x_(0,a)+z=0 for a=0,1. The latter two replace the old pair, and elimination of z makes this transfer +J instead of −J. The previous two live coordinates now occur once rather than twice at the wrap and z occurs exactly three times. This realizes |1+(−1)^k tr P| at order 2k+1 with unchanged caps.

* All transfers J give tr P=2^k. Thus the order 2k presentation realizes 2^k−(−1)^k, and 2k+1 realizes 2^k+(−1)^k. In particular the earlier 2k+5 upper bound for 2^k+1 becomes 2k for odd k and 2k+1 for even k (k≥2). This is not a lower bound.
* Using one J and k−1 copies of T=[[1,1],[1,0]] instead gives tr P=(1,1)T^(k−1)(1,1)^t=F_(k+2), with F_1=F_2=1. This gives the same two size bounds for F_(k+2)±1, with sign chosen by parity.

The equal-copy constraint is forced by the paired relation, not imposed as a separate load-consuming wire. The rank-one wrap, not the special doubling recurrence, is what guarantees cyclicity. No connection to either Erdős conjecture is claimed.

## Sharp trace with a prescribed number of doublings

Call a transfer equal to J a full doubling. For s≥1 full doublings and m other transfers, the **maximum trace is 2^(s−1) F_(m+3)**. If m≥2, every maximizing schedule places the non-J transfers in a single consecutive cyclic run. This is a bound on trace in the indicated template, not a minimum order theorem for general bounded-load matrices.

Write the intervening non-J run lengths as l_1,…,l_s. Since J=u u^t for u=(1,1)^t, the trace factors into the scalars u^t W_i u of the runs. Starting at u, an input with nonnegative sorted coordinates a≥b has output sorted coordinatewise ≤(a+b,a) for any non-J transfer: achieving the sum in both rows would require J when both entries are positive, and if b=0 the second bound holds anyway. The Fibonacci transfer attains each bound, so each run's maximum is F_(l_i+3). Finally, for a,b≥1 the Fibonacci recurrence gives
```
2 F_(a+b+3) − F_(a+3) F_(b+3) = F_a F_b > 0.
```
Merging two nonempty runs and leaving a zero-length run therefore strictly increases the product. A single run attains the stated optimum. In particular, the first trace level below 2^k among such clocks is 3·2^(k−2), and the next tier with two non-doubling transfers is 5·2^(k−3) when at least one doubling remains.

The following census independently checks each fixed-doubling maximum for all 1,118,464 words of lengths two through five (including words with zero doublings, which impose no test on the formula).

```js
const F=[0,1];for(let i=2;i<=10;i++)F[i]=F[i-1]+F[i-2];
let words=0;
for(let k=2;k<=5;k++){
 const mx=new Array(k+1).fill(-1);
 function walk(j,s,a,b,c,d){
  if(j===k){words++;mx[s]=Math.max(mx[s],a+d);return;}
  for(let t=0;t<16;t++){
   const u=t&1,v=t>>1&1,w=t>>2&1,z=t>>3&1;
   walk(j+1,s+Number(t===15),u*a+v*c,u*b+v*d,w*a+z*c,w*b+z*d);
  }
 }
 walk(0,0,1,0,0,1);
 for(let s=1;s<=k;s++)if(mx[s]!==2**(s-1)*F[k-s+3])throw Error("maximum");
}
if(words!==1118464)throw Error("word count");
```

## Exact replay

```js
const det=A=>{
 A=A.map(a=>a.map(BigInt));let prev=1n,sgn=1n;
 for(let k=0;k<A.length-1;k++){
  if(!A[k][k]){const i=A.findIndex((a,i)=>i>k&&a[k]);if(i<0)return 0n;
   [A[k],A[i]]=[A[i],A[k]];sgn=-sgn;}
  const p=A[k][k];
  for(let i=k+1;i<A.length;i++){
   for(let j=k+1;j<A.length;j++)A[i][j]=(p*A[i][j]-A[i][k]*A[k][j])/prev;
   A[i][k]=0n;
  } prev=p;
 }
 const d=sgn*A.at(-1).at(-1);return d<0n?-d:d;
};
let checks=0;
for(let k=2;k<=24;k++)for(const fib of [false,true])for(const flip of [false,true]){
 let n=2*k+Number(flip), A=Array.from({length:n},()=>new Array(n).fill(0)),row=0;
 function eq(...v){if(new Set(v).size!==v.length)throw Error("repeat");
  for(const j of v)A[row][j]=1;row++;}
 for(let i=0;i<k-1;i++){
  eq(2*i+2,2*i,2*i+1);
  if(fib)eq(2*i+3,2*i);else eq(2*i+3,2*i,2*i+1);
 }
 if(!flip){eq(0,2*k-2,2*k-1);eq(1,2*k-2,2*k-1);}
 else{eq(2*k,2*k-2,2*k-1);eq(0,2*k);eq(1,2*k);}
 const sum=a=>a.reduce((s,x)=>s+x,0);
 if(row!==n||A.some(a=>sum(a)>3)||A[0].some((_,j)=>sum(A.map(a=>a[j]))>3))throw Error("load");
 let a=0n,b=1n;for(let i=0;i<k+2;i++)[a,b]=[b,a+b];
 const D=fib?a:2n**BigInt(k);
 const want=D+BigInt((k%2?1:-1)*(flip?-1:1));
 if(det(A)!==want)throw Error(JSON.stringify([k,fib,flip]));
 checks++;
}
if(checks!==92)throw Error("count");
```
