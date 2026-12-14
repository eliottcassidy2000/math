# Every marked terminal step costs at most one rank after a shared column cut

Combine [Shannon's one-pulse-per-step representation](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md) with [Parmenides's endpoint-phase rank witness](https://github.com/eliottcassidy2000/abstract-structures/blob/229cf13bda56347724d8f74ba0a8c3357c188b3a/abstract-concepts/gilbreath-phase-adapted-prime-label-rank-bound.md). Instead of charging rank two for every moving Lucas column, pick a common no-switch strip for **all** the pulse shifts. The resulting bound is one rank per pulse on the retained rectangle, and at most one extra rank for each omitted column when it is restored.

Use n for the prefix's number of top half-gaps, r for the maximum number of right deletions, and H for the allowed odd sibling toll. If a wall path has these budgets, Shannon's representation writes the prime labels b_i through index n−r−1 as the XOR of at most r+H+1 terms

    1[j is a binary submask of n−e−i],   1≤e≤r+1.

Let B>r be dyadic and let n=B V+t with 0≤t<B. Take the label rectangle b_(t+Bx+y) with 0≤x,y<B. If n≥B², the subrectangle of columns 0≤y≤B−r−1 lies within the available label range because its last index is t+B²−r−1≤n−r−1. On that subrectangle every e experiences the same borrow:

    n−e−(t+Bx+y) = B(V−x−1) + (B−e−y),   0≤B−e−y<B.

For dyadic B, the submask test is the product of one high-bit row function and one low-bit column function. Each pulse has rank at most one over F₂. Thus the retained B×(B−r) matrix A has rank at most r+H+1. The entire rectangle, even if its final r columns go beyond the pulse-read range, has rank at most **H+2r+1** after restoring those r columns. No read of any prime labels near the endpoint is required: the adapted rectangle is inside the first B(B+1) labels for every endpoint.

If R_B is the least full-rectangle rank over the B starting phases, every path to one of the r+1 newest gaps at every n≥B² pays at least

    R_B−2r−1

odd siblings. A direct rank audit of the retained columns can only improve the bound. The previously checked all-phase ranks of 1,021 (B=1,024) and 2,045 (B=2,048) already give:

| Earliest gap index | Newest gaps retained as targets | Toll lower bound |
|---:|---:|---:|
| 1,048,576 | 32 | 958 |
| 4,194,304 | 32 | 1,982 |
| 4,194,304 | 256 | 1,534 |
| 4,194,304 | 512 | 1,022 |

The lost rank is paid once for the entire strip, not once per pulse. Compared with the [shared strip for periodic-piece templates](https://github.com/eliottcassidy2000/abstract-structures/blob/2337c5a1ec47989e106467d9a58bd2cc333b4273/cards/marked-ray-escape/gilbreath-terminal-rank-shared-borrow-stripe.md), the retarded-pulse basis has one Lucas factor instead of a sum of two cutoff terms. This gives a different tradeoff from short-prefix [support-union](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md#two-ways-to-read-the-same-columns) and [support antichain](https://github.com/eliottcassidy2000/math/blob/02b638c6af2a6633cc8c27aaa0c1aec9e0e802de/research/gilbreath_terminal_lucas_antichain_permanent_budget_20261214.md) witnesses. This excludes bounded-height terminal origins; it does not bound the actual wall from unbounded heights or from the moving middle. In particular it does not sidestep [the parity-only barrier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/odd-pascal-rays-and-the-twin-prime-barrier.md).

## Exact rank after deletion, rather than subtracting the width of the cut

The direct audit over **every** shifted phase shows full column rank for all displayed bands from the newest 16 onward. For B=2048 and newest 32, the surviving 2017 columns have full rank at each of the 2048 phases. Thus the permanent lower bound is **1985** rather than 1982. For newest 512 it is **1025** rather than 1022. The audit reads the same prime prefix as the inherited full-square witness, ending at prime 71,415,373 for B=2048.

| B | newest gaps | Min retained rank | Permanent floor at n≥B² |
|---:|---:|---:|---:|
| 1024 | 1 | 1021 | 1020 |
| 1024 | 8 | 1016 | 1008 |
| 1024 | 16 | 1009 | 993 |
| 1024 | 32 | 993 | 961 |
| 1024 | 64 | 961 | 897 |
| 1024 | 128 | 897 | 769 |
| 1024 | 256 | 769 | 513 |
| 1024 | 512 | 513 | 1 |
| 2048 | 1 | 2045 | 2044 |
| 2048 | 8 | 2040 | 2032 |
| 2048 | 16 | 2033 | 2017 |
| 2048 | 32 | 2017 | 1985 |
| 2048 | 64 | 1985 | 1921 |
| 2048 | 128 | 1921 | 1793 |
| 2048 | 256 | 1793 | 1537 |
| 2048 | 512 | 1537 | 1025 |
| 2048 | 1024 | 1025 | 1 |

In the rollback replay a globally numbered column y keeps its original vertical data through phase y, and takes the one-row-shifted version thereafter. The additional right strip removes it exactly when its rotated horizontal coordinate is at least B−r. This gives the two insertion intervals in the code. The audit does not require measuring actual rows near the endpoint.

```js
function exactRanks(B,limit,bands) {
 const cap=B*(B+1), A=new Uint8Array((limit>>1)+1), bits=new Uint8Array(cap);
 for(let p=3;p*p<=limit;p+=2)if(!A[p>>1])for(let q=p*p;q<=limit;q+=2*p)A[q>>1]=1;
 let count=0,last=0;for(let p=3;p<=limit&&count<cap;p+=2)if(!A[p>>1]){bits[count++]=(p>>1)&1;last=p;}
 if(count!==cap)throw Error("prime bound");
 const col=Array.from({length:B},(_,y)=>{let u=0n;for(let x=B-1;x>=0;x--)u=(u<<1n)|BigInt(bits[B*x+y]);return u});
 const hi=1n<<BigInt(B-1), res=[];
 for(const r of bands){
   const seg=Array.from({length:2*B},()=>[]);
   function add(l,h,v){l+=B;h+=B;for(;l<h;l>>=1,h>>=1){if(l&1)seg[l++].push(v);if(h&1)seg[--h].push(v);}}
   for(let y=0;y<B;y++){
     add(Math.max(0,y-B+r+1),y+1,col[y]);
     if(y+r+1<B)add(y+r+1,B,(col[y]>>1n)|(bits[B*B+y]?hi:0n));
   }
   const basis=new Map(),stk=[], hist={};let min=B,phase=-1;
   function dfs(i){
     let h=stk.length;
     for(let v of seg[i])while(v){const b=v&(-v),x=basis.get(b);if(x)v^=x;else{basis.set(b,v);stk.push(b);break;}}
     if(i>=B){const z=stk.length;hist[z]=(hist[z]??0)+1;if(z<min){min=z;phase=i-B;}}
     else{dfs(2*i);dfs(2*i+1);}
     while(stk.length>h)basis.delete(stk.pop());
   }
   dfs(1);res.push({r,min,phase,hist,floor:min-r-1});
 }
 return {B,last,res};
}
const a=exactRanks(1024,17000000,[0,7,15,31,63,127,255,511]);
const b=exactRanks(2048,75000000,[0,7,15,31,63,127,255,511,1023]);
if(a.last!==16307021 || b.last!==71415373 || String(a.res.map(v=>v.min))!=="1021,1016,1009,993,961,897,769,513" || String(b.res.map(v=>v.min))!=="2045,2040,2033,2017,1985,1921,1793,1537,1025")throw Error("rank audit");
console.log(a,b);
```
