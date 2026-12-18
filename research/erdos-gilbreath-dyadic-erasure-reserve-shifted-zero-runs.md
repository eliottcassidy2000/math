# The moving Gilbreath parity reserve is exactly a shifted zero-run test

This sharpens the zero threshold in [Fermat's moving-tail erasure certificate](https://github.com/eliottcassidy2000/math/blob/64c5121701b52c34cfcca434d15c3be54548e8f2/research/fermat-gilbreath-moving-tail-erasure-decoder-and-336-cut-through-thirty-million.md). Erase the last L prime phases, with L a power of two. For the deepest q rows at endpoint m, the minimum possible odd count under all erased-phase completions is zero **if and only if a contiguous block of q−L entries in one fixed binary sequence is zero**. For L<q≤2L its entire value is the Hamming weight of a Pascal transform of that same block.

At L=16 through 30,000,000, the smallest uniform width that guarantees even **one** robust odd cell is exactly **41**. Width 40 fails just once, at prime 23,061,209. Width 32 fails 35 times, including nine successive endpoints from 23,061,053 through 23,061,209. This does not pay the larger actual half-gap budgets, and is neither an infinite cutoff nor a proof of Gilbreath.

## Fixed sequence and transfer

Index odd primes by P_0=3. Put a_i=(P_i−1)/2 mod 2 and w_m=Σ_{t⊆m} a_t mod 2. Let S shift an index back one place and set D=I+S over F₂. Reading the deep diagonal outward gives b_r=D^r w_m for r=0,…,q−1: Pascal's recursion gives this identity, with b_0=w_m and b_r at depth m−r. Erasing the latest L phases independently complements each class of r modulo L, by the full low-bit Pascal matrix on one period, as in Fermat's proof.

Because L is dyadic, D^L=I+S^L. Thus consecutive reads in each residue class differ by

    b_r+b_(r+L) = D^r w_(m−L),    0≤r<q−L.

The robust weight is zero iff every residue class is constant, exactly when every displayed bit is zero. The triangular transform from (w_(m−L),…,w_(m−q+1)) to these bits has diagonal ones, proving the zero criterion. For q≤2L a residue class has at most two rows, so its minority count is precisely the pair disagreement when it has two rows. That gives the full-weight formula in this range. For q≤L the erasure can kill every row; the nontrivial statement starts at q=L+1.

The fixed sequence w is not eventually periodic for actual primes. Over F₂ its generating function is W(z)=(1+z)^−1 A(z/(1+z)), an invertible rational substitution. Thus W is rational iff A is rational, and rational binary sequences are exactly those that are eventually periodic. [Shiu's strings of congruent primes](https://doi.org/10.1112/S0024610799007863), applied mod 4 to each odd class, give arbitrarily long constant runs of both values in a. Hence w is not eventually periodic. In particular the minimum-width read q=L+1 is itself an aperiodic bit stream, and every fixed q>L has infinitely many endpoints with at least one robust odd cell. This says nothing about the length of a zero run far out, and it does not bound the actual next gap.

## Replay

The two independent moving-strip expressions agree at all tested endpoints for widths 17, 24 and 32. The direct zero-run test certifies the sharp 41 threshold. The short-width identity is a dyadic readout mechanism, distinct from an integer bound on a driver.

```js
function scan(X,L){
 const c=new Uint8Array(X+1), p=[];
 for(let n=3;n<=X;n+=2)if(!c[n]){p.push(n);if(n*n<=X)for(let k=n*n;k<=X;k+=2*n)c[k]=1;}
 const w=Uint8Array.from(p,n=>(n>>1)&1);
 for(let t=1;t<w.length;t*=2)for(let i=0;i<w.length;i++)if(i&t)w[i]^=w[i^t];
 const A=[L+1,L+L/2,2*L],stats=A.map(q=>({q,n:0,zero:0,max:0,lo:null,hi:null,history:Array(q-L+1).fill(0)}));
 const row=new Uint8Array(2*L),z=new Uint8Array(L);
 function push(a,x){for(let r=0;r<a.length;r++){const old=a[r];a[r]=x;x^=old;}}
 for(let m=0;m<w.length;m++){
  push(row,w[m]);push(z,m>=L?w[m-L]:0);
  for(const s of stats)if(m>=s.q){
   let b=0,bb=0;
   for(let r=0;r<s.q-L;r++){b+=row[r]^row[r+L];bb+=z[r];}
   if(b!==bb)throw Error("transfer");
   s.n++;s.history[b]++;
   if(b===0){
    if(!s.run)s.start=m;
    s.zero++;s.run=(s.run??0)+1;
    if(s.run>s.max){s.max=s.run;s.lo=p[s.start];s.hi=p[m];}
   }else s.run=0;
  }
 }
 return stats.map(({run,start,...s})=>s);
}

function zeros(X,L){
 const c=new Uint8Array(X+1), p=[];
 for(let n=3;n<=X;n+=2)if(!c[n]){p.push(n);if(n*n<=X)for(let k=n*n;k<=X;k+=2*n)c[k]=1;}
 const w=Uint8Array.from(p,n=>(n>>1)&1);
 for(let t=1;t<w.length;t*=2)for(let i=0;i<w.length;i++)if(i&t)w[i]^=w[i^t];

 const r=[40,41].map(q=>({q,zero:0,ends:[]}));
 let run=0;
 for(let j=1;j+L<w.length;j++){
   run=w[j]?0:run+1;
   for(const a of r)if(j+L>=a.q&&run>=a.q-L){a.zero++;a.ends.push(p[j+L]);}
 }
 return r;
}
const r=scan(30000000,16),z=zeros(30000000,16);
if(JSON.stringify(r.map(x=>[x.q,x.n,x.zero,x.max]))!==
   '[[17,1857841,928715,24],[24,1857834,7237,17],[32,1857826,35,9]]')
 throw Error(JSON.stringify(r));
if(JSON.stringify(z.map(x=>x.ends))!=='[[23061209],[]]')throw Error(JSON.stringify(z));
```
