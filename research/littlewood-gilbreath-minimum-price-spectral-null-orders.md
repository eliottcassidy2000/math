# Optimal higher-degree polynomial probes for minimum-sign zero-mixed rows

Use the [minimum-sign block classification](https://github.com/eliottcassidy2000/math/blob/8e9a090d3c2072c59a59bc016ef8cc3842ce5eb9/research/gilbreath-minimum-sign-quadratic-cubic-probe-transition.md). At width 64, exact multiplicities of the root at z=1 depend sharply on single-edit rank. In particular, rank 6 has four rows of multiplicity 6, rank 8 has two, but ranks 4 and 10 can only reach multiplicity 5. These are virtual polynomial probes: multiplicity m kills all degrees below m, not degree m itself.

| Width-64 rank | Highest multiplicity | Number of maximizers | Block-pair code for one |
|---:|---:|---:|---|
| 0 | 6 | 2 | CBBCBCCB |
| 2 | 4 | 16,624 | BDEHAABD |
| 4 | 5 | 684 | EHHFAADC |
| 6 | 6 | 4 | BHENELBC |
| 8 | 6 | 2 | NGDGIDIN |
| 10 | 5 | 920 | MMMHAFCM |
| 12 | 4 | 42,368 | MMMLAFMM |
| 14 | 3 | 59,392 | MMMMBMMM |
| 16 | 7 | 2 | NMMNMNNM |

Every odd rank has maximal multiplicity exactly two because its number of rank-zero blocks is odd. The count includes both global signs. The pair codes A through N are the order of the fourteen allowed block pairs in the replay.

## The two endpoint ranks reduce exactly to Littlewood polynomials

At rank zero all blocks are freely oriented second-difference stencils and the full polynomial is
```
(1−z)^2 (1+z) A(z⁴),      A Littlewood of length P/4.
```
At full single rank, every pair has oppositely oriented third-difference stencils, and the full polynomial is
```
(1−z)^3 (1−z⁴) B(z⁸),     B Littlewood of length P/8.
```
Both maps are bijections and substitution by a positive power preserves multiplicity at 1. Thus if M(N) is the maximal multiplicity at 1 of a length-N Littlewood polynomial, the optimal probe multiplicities are **2+M(P/4)** and **4+M(P/8)**. In particular the previous Thue–Morse lower bounds are optimal at the two endpoint ranks through width 1,024, and at full rank through width 2,048: [the published exact Littlewood length table](https://arxiv.org/abs/1912.03491) gives M(2^j)=j at the lengths needed through 256 (the very short cases also follow directly). This transfer is exact, not an analogy with ordinary prime-gap differences.

The census at short lengths also gives rigidity: for length N=2,4,8,16,32 the unique maximizing Littlewood string up to overall sign is Thue–Morse. At length 32 the numbers of strings of multiplicity at least 1,2,3,4,5,6 are 601,080,390; 8,908,546; 34,888; 78; 2; 0. Consequently at rank zero through width 128 and full rank through width 256 the only maximizers are the two Thue–Morse lifts. No uniqueness is asserted at larger lengths.

## Exact meet-in-the-middle replay

Find the coefficients at the root by summing the stencil against binomial columns binom(j,k). The sign status of each four-source block is carried by the two variables a (rank-zero) and s (positive), exactly one of which is nonzero. Split the block pairs in half and build signed moment vectors and ranks. Match opposite vectors and add ranks. At width 64 each half has only 14^4=38,416 candidates, instead of 14^8 full rows. All exact binomial values and counts below fit int53.

```js
const census=P=>{
const local=[[1,1,0,0],[1,-1,0,0],[-1,1,0,0],[-1,-1,0,0],[0,1,1,0],[0,-1,1,0],[0,1,-1,0],[0,-1,-1,0],[1,0,0,1],[-1,0,0,1],[1,0,0,-1],[-1,0,0,-1],[0,0,1,-1],[0,0,-1,1]];
const L=P/4,B=L/2,K=10,X=Array.from({length:P},(_,j)=>{let a=[1];for(let i=1;i<K;i++)a.push(a[i-1]*(j-i+1)/i);return a});
const blocks=Array.from({length:B},(_,b)=>local.map(([a,c,s,t])=>{const V=[[a,s],[c,t]].flatMap(([x,y])=>x?[x,-x,-x,x]:[y,-3*y,3*y,-y]);return [Number(!!s)+Number(!!t),Array.from({length:K},(_,k)=>V.reduce((r,v,i)=>r+v*X[8*b+i][k],0))]}));
function sums(from,to){let out=[],A=Array(K).fill(0);function go(q,r,w){if(q===to){out.push([r,A.slice(),w]);return}for(let j=0;j<14;j++){let [s,V]=blocks[q][j];for(let k=0;k<K;k++)A[k]+=V[k];go(q+1,r+s,w+String.fromCharCode(65+j));for(let k=0;k<K;k++)A[k]-=V[k]}}go(from,0,"");return out;}
const U=sums(0,B>>1),V=sums(B>>1,B),out=[],examples=[];
for(let k=2;k<=K;k++){
 const M=new Map();for(const [r,a,w] of U){const key=a.slice(0,k).join(",");if(!M.has(key))M.set(key,[]);const arr=M.get(key);if(!arr[r])arr[r]=[0,w];arr[r][0]++}
 const cnt=Array(L+1).fill(0),e=[];for(const [r,a,w] of V){const a1=M.get(a.slice(0,k).map(j=>-j).join(","));if(a1)a1.forEach(([n,x],r0)=>{cnt[r+r0]+=n;if(!e[r+r0])e[r+r0]=x+w})}
 out.push(cnt);examples.push(e);if(!cnt.some(Boolean))break;
}
return {P, out, examples};
};
for(const P of [8,16,32,64]){
 const r=census(P);
 const max=r.out[0].map((_,i)=>{
   const j=r.out.findLastIndex(a=>a[i]);
   return [j+2,r.out[j][i],r.examples[j][i]];
 });
 console.log({P,max});
}
const words=N=>{
const K=10,H=N/2,momst=Array.from({length:N},(_,j)=>{let l=[1];for(let k=1;k<K;k++)l.push(l[k-1]*(j-k+1)/k);return l;});
function sums(off){let A=[];const z=Array(K).fill(0);function rec(j,sg){if(j===H){A.push([z.slice(),sg]);return}const a=momst[off+j];for(let k=0;k<K;k++)z[k]+=a[k];rec(j+1,sg+"+");for(let k=0;k<K;k++)z[k]-=2*a[k];rec(j+1,sg+"-");for(let k=0;k<K;k++)z[k]+=a[k];}rec(0,"");return A;}
const A=sums(0),B=sums(H),out=[2**N];let example=null;
for(let k=1;k<=K;k++){const M=new Map();for(const [v,s] of A){const x=v.slice(0,k).join(",");if(!M.has(x))M.set(x,[1,s]);else M.get(x)[0]++;}let n=0,y=null;for(const [v,s] of B){const a=M.get(v.slice(0,k).map(z=>-z).join(","));if(a){n+=a[0];if(!y)y=a[1]+s;}}out.push(n);if(!n)break;example=y;}
return {N,out,example};};
for(const n of [2,4,8,16,32]) console.log(words(n));
```

The [complete actual-prime atlas at width eight](https://github.com/eliottcassidy2000/math/blob/ce16d07753699f69897b8716aa094c4eb5ae0d35/research/littlewood-gilbreath-zero-mixed-complete-prime-alphabet.md) is a different population: actual prime windows produce the frozen rows, but need not attain the minimum reference sign price. This result does not prove the prime-anchored Gilbreath conjecture.
