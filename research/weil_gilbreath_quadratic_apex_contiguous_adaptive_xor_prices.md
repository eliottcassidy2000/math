# Contiguous adaptive XORs for the quadratic Gilbreath apex

This restricts the [arbitrary adaptive XOR protocol](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/research/gilbreath_quadratic_apex_exact_adaptive_xor_price.md) to XORs of contiguous seed slots, with or without a wrong answer. The input is a supplied screen and fixed seed parity, not a random prime model.

Let q=z₀z₁+z₁z₂+⋯+z_(n−2)z_(n−1) over F₂. This is the alternating cap-three apex model at n=2^s+1; at other widths it is the full path quadratic, not a claim that those widths have the full Pascal edge stencil. On the [43–107 screened cone](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/research/gilbreath_quadratic_apex_exact_adaptive_xor_price.md) all five free bits occur in the abstract screen and this q is the named apex divided by two.

## Exact prices

| Full path length | Arbitrary adaptive XOR, clean | Contiguous adaptive XOR, clean | Adaptive individual bits, clean |
|---:|---:|---:|---:|
| 3 | 2 | 2 | 3 |
| 4 | 3 | 3 | 4 |
| 5 | 3 | 3 | 4 |
| 6 | 4 | 4 | 6 |
| 7 | 4 | 4 | 7 |
| 8 | 5 | 5 | 8 |
| 9 | 5 | **6** | 8 |

Thus locality first exacts a price at nine in this checked family. The five-bit actual-prime *screen* still attains the arbitrary clean optimum with intervals. One optimal tree reads intervals [0,2] and [0,3]. If the responses are 00, return bit 1 from interval [1,1]; on 01, return the complement of [1,4]; on 10, return the complement of [2,4]; on 11 return zero. Here an interval symbol denotes the XOR of the high-bit indicators in that interval, not an integer sum.

For that five-bit screen with one adversarial wrong reply:

| Observer | Worst-case reads |
|---|---:|
| Arbitrary adaptive XOR, no repeats | 6 |
| Contiguous adaptive XOR, repeats allowed | 6 |
| Contiguous adaptive XOR, no repeats | **7** |
| Contiguous fixed XOR bank | **9** |

The arbitrary adaptive comparison is [Parmenides's six-read theorem](https://github.com/eliottcassidy2000/each-problem/blob/974e06ab996ee9ea1b30e05b4f54c118d1b4e13e/gilbreath/quadratic-apex-one-lie-six-adaptive-seven-fixed.md). The interval-only restrictions are essential: the answer can be computed without reconstructing all five bits, but repeated exact contiguous questions and arbitrary distinct linear questions have different fault costs.

## Why fixed intervals cost nine, and why the finite dynamic programs are exact

A probe on [i,j] is an edge between prefix vertices i and j+1. For difference u between possible seed words, the changed responses are the edges of its prefix cut. On a path quadratic, the translations that never change q are 0 when n is even, and 0 plus the word 101…101 when n is odd. This follows from the endpoint equations in the polar radical, and q is zero on that radical. In particular **every singleton prefix cut** is an apex-relevant difference for n≥3. To correct one lie in a fixed interval bank, every such cut must have ≥3 edges. Parallel repeats do not escape the degree sum bound; with six prefix vertices it is nine. A 3-edge-connected graph on six vertices with nine edges (e.g. K₃,₃) attains it. This is the quadratic refinement of the [singleton-apex interval cut theorem](https://github.com/eliottcassidy2000/math/blob/c43c7eeaae3a2e675422c157276569927e91a3a6/research/weil_gilbreath_singleton_apex_interval_xor_fault_cost.md).

The clean recurrence ends at a monochromatic candidate set and otherwise tries every allowed probe, accepting one only if both branches can finish in the remaining budget. The noisy recurrence keeps A₀,A₁, candidates that have used zero or one disagreement. If the answer is b, then A₀'=A₀∩{probe=b} and A₁'=(A₁∩{probe=b})∪(A₀∩{probe≠b}). An empty or monochromatic union ends the search. In the no-repeat case the state includes the exact set of unused intervals; a memoized result from another available bank is not reused. These recursions search all deterministic binary answer policies. They do not treat the error as random or assume all screened states are realized by primes. See [joint cap-three run pins](https://github.com/eliottcassidy2000/each-problem/blob/27d3e96c54b924ee99c5b7c1fb52510f1fac1828/gilbreath/cap-three-joint-apices-run-parity-vector.md) for a separate counting model.

```js
function solve(n,E,kind,maxdepth=n){
 const Q=1<<n;let all=(1n<<BigInt(Q))-1n,one=0n;const P=[];
 for(let x=0;x<Q;x++)if(E.reduce((a,i)=>a^((x>>i&1)&(x>>(i+1)&1)),0))one|=1n<<BigInt(x);
 const parity=x=>x?1^parity(x&(x-1)):0;
 const X=kind==="point"?Array.from({length:n},(_,i)=>1<<i):Array.from({length:n},(_,i)=>Array.from({length:n-i},(_,j)=>((2<<j)-1)<<i)).flat();
 for(const m of X){let b=0n;for(let x=0;x<Q;x++)if(parity(x&m))b|=1n<<BigInt(x);P.push([m,b]);}
 const memo=new Map;let visits=0;
 function go(A,d){
  const oneA=A&one;if(!oneA||oneA===A)return true;
  if(!d)return false;
  const B=memo.get(A);if(B?.s<=d)return true;if(B?.f>=d)return false;
  visits++;
  for(const [m,p] of P){const Y=A&p,N=A^Y;if(!Y||!N)continue;if(go(Y,d-1)&&go(N,d-1)){memo.set(A,{...B,s:d,m,N,Y});return true;}}
  memo.set(A,{...B,f:d});return false;
 }
 for(let d=0;d<=maxdepth;d++)if(go(all,d))return {d,visits,m:memo.get(all)?.m};
 return {d:null,visits};
}
for(let n=3;n<=9;n++){const E=Array.from({length:n-1},(_,i)=>i);console.log({n,interval:solve(n,E,"interval",Math.min(n,7)),point:solve(n,E,"point",Math.min(n,8))});}

function lie(n,maxd,distinct){
 const Q=1<<n,X=Array.from({length:n},(_,i)=>Array.from({length:n-i},(_,j)=>((2<<j)-1)<<i)).flat(),P=[];
 const pc=x=>x?1^pc(x&(x-1)):0;
 let one=0,all=n===5?0xffffffff:(1<<Q)-1;
 for(let a=0;a<Q;a++){let z=0;for(let j=0;j<n-1;j++)z^=(a>>j&1)&(a>>(j+1)&1);if(z)one|=1<<a;}
 for(const m of X){let q=0;for(let a=0;a<Q;a++)if(pc(a&m))q|=1<<a;P.push(q);}
 const mem=Array.from({length:maxd+1},()=>new Map);
 let tested=0;
 function f(A,B,L,d){
  const U=A|B;if(!(U&one)||!(U&~one))return true;if(!d||!L)return false;
  const key=BigInt(A>>>0)|(BigInt(B>>>0)<<32n)|(distinct?BigInt(L)<<64n:0n);
  if(mem[d].has(key))return mem[d].get(key);
  tested++;
  for(let M=L;M;M&=M-1){const h=M&-M,j=31-Math.clz32(h),p=P[j],l=distinct?L^h:L;
   if(f(A&~p,(B&~p)|(A&p),l,d-1)&&f(A&p,(B&p)|(A&~p),l,d-1)){mem[d].set(key,true);return true;}
  }
  mem[d].set(key,false);return false;
 }
 for(let d=0;d<=maxd;d++)if(f(all,0,(1<<P.length)-1,d))return {d,tested};
 return {d:null,tested};
}
console.log({repeat:lie(5,9,false),distinct:lie(5,9,true)});
```
