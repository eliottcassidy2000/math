# The exact first full occurrence-clique witnesses at Rule 90 widths 10–12

The [occurrence-cograph certificate](https://github.com/eliottcassidy2000/math/blob/6cf93eace01414b4f9ea43ac857c5634c56d8cca/research/hardy-gilbreath-occurrence-cograph-prime-stencil-memory.md) closes the arbitrary stationary-machine bound through row twelve. An independent segmented replay and a min-max deadline recursion locate the **first full clique certificate** in each of rows 10–12. In particular width twelve goes from 4,095 to 4,096 on one prime arrival:

| Rule 90 width | First full clique endpoint | Past buffer on the final window | Its following word |
|---:|---:|:---|:---|
| 10 | 15,015,899 | 0000000010 | 1111101100 |
| 11 | 65,832,469 | 00011110000 | 11111110111 |
| 12 | 298,208,423 | 000011000100 | 111110101000 |

The row-twelve window starts at 298,207,919. Immediately before the final arrival the certificate has 4,095 conflicting occurrences. Width twelve already forces at least 3,654 states through \(10^8\) and 4,084 through \(2.5\cdot10^8\). These are bounds for arbitrary stationary exact-lookahead machines, not just for quotients of the buffer. They do not say that the minimum machine size *first* reached \(2^w\) on that prime; programs could be forced by constraints stronger than pair conflict.

## The optimal deadline uses min and max, not a repeated search

For a past buffer \(b\), let \(g(b)\) be the next \(w\) outputs on the zero future. That is a bijection because the tap on the oldest bit is 1, making the reverse reconstruction triangular. Linearity makes the output difference of two buffers independent of any common future. For occurrences represented as \((f,g)\), where \(f\) is a future word, incompatibility is exactly
\[
\operatorname{lcp}(f,f')>\operatorname{lcp}(g,g').
\]
When past output prefixes match, the future must share its next bit for the occurrences to conflict. Once that input bit is fixed, opposite next output bits are fully adjacent, so each output branch can choose its later future separately.

At the leaf of an alternating input/output prefix trie, date \((f,g)\) by the first endpoint of a witnessing window, or infinity if absent. To obtain a *full* clique, both children of the next output choice have to be present: take their maximum date. Only one next input choice is needed: take the minimum date over such choices. This evaluates the exact first endpoint bottom-up in \(O(4^w)\) after the streaming scan. Replacing the leaf dates by indicators and using sum in place of the maximum across output children computes the largest clique on any prescribed prefix. This is different from the [older pair-specific buffer tests](https://github.com/eliottcassidy2000/math/blob/aada3b88fd3dc79c2f11c696670594f6aec6c5bc/research/gilbreath-row-twelve-4096-buffer-classes-pair-specific-futures.md): here each chosen leaf is one actual occurrence and stays fixed across all its comparisons.

A full \(2^w\)-clique cannot be found earlier by allowing truncated future windows: each response has a sibling with the same first \(w-1\) output bits and opposite last output, and the two occurrences must share \(w\) future input bits. So a full clique needs complete windows at every leaf. A short-window clique can still improve a *partial* count, which is not claimed here.

## Segmented replay

Bits are the parity of consecutive odd-prime half-gaps. The code stores first witness endpoints rather than the prime list. Arithmetic is exact in the tested ranges.

```js

function run(N,w,cutoffs){
 const M=1<<w,mask=M-1, winMask=M*M-1;
 const parity=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1;};
 let taps=0;for(let i=0;i<w;i++)if((i&w)===i)taps|=1<<(w-1-i);
 const out=Uint16Array.from({length:M},(_,x)=>{let y=0;for(let i=0;i<w;i++)y=2*y+parity((x<<i)&taps);return y;});
 if(new Set(out).size!==M)throw Error("noninjective");
 const primes=[];for(let p=3;p*p<=N;p+=2)if(primes.every(q=>p%q))primes.push(p);
 const B=1<<19,C=new Uint8Array(B),S=new Uint32Array(M*M),results=[];
 let prev=0,word=0,count=0,k=0;
 function read(limit){
  let d=M,V=Uint16Array.from(S,x=>+(x>0)),T=S;
  while(d>1){
    const n=d>>1,U=new Uint16Array(n*n),R=new Uint32Array(n*n);
    for(let i=0;i<n;i++)for(let j=0;j<n;j++){
      const a=2*i*d+2*j,b=a+d,z=i*n+j;
      U[z]=Math.max(V[a]+V[a+1],V[b]+V[b+1]);
      const x=T[a]&&T[a+1]?Math.max(T[a],T[a+1]):4294967295;
      const y=T[b]&&T[b+1]?Math.max(T[b],T[b+1]):4294967295;
      if(Math.min(x,y)!==4294967295)R[z]=Math.min(x,y);
    }
    d=n;V=U;T=R;
  }
  if((V[0]===M)!==!!T[0])throw Error("inconsistent");
  results.push([limit,V[0],T[0]]);
 }
 for(let lo=3;lo<=N;lo+=2*B){
   const hi=Math.min(N,lo+2*B-2);C.fill(0);
   for(const p of primes){if(p*p>hi)break;let x=Math.max(p*p,Math.ceil(lo/p)*p);if(!(x&1))x+=p;
     for(;x<=hi;x+=2*p)C[(x-lo)>>1]=1;}
   for(let p=lo;p<=hi;p+=2){
     while(k<cutoffs.length&&p>cutoffs[k])read(cutoffs[k++]);
     if(C[(p-lo)>>1])continue;
     if(prev){
       word=((word<<1)|(((p-prev)>>1)&1))&winMask;
       if(++count>=2*w){const index=(word&mask)*M+out[word>>>w];if(!S[index])S[index]=p;}
     }
     prev=p;
   }
 }
 while(k<cutoffs.length)read(cutoffs[k++]);
 return results;
}
const runs=[
 [15015899,10,[15015897,15015899],15015899],
 [65832469,11,[65832467,65832469],65832469],
 [298208423,12,[100000000,250000000,298208421,298208423],298208423],
];
for(const [end,w,cuts,expected] of runs){
 const rows=run(end,w,cuts);
 if(rows.at(-1)[2]!==expected||rows.at(-1)[1]!==2**w||rows.at(-2)[2])throw Error([w,rows]);
 if(w===12&&String(rows.map(x=>x[1]))!=="3654,4084,4095,4096")throw Error(rows);
 console.log(w,rows);
}
```

Only the finite parity-memory test is at issue here. Nothing in the argument certifies the integer Gilbreath leading wall.
