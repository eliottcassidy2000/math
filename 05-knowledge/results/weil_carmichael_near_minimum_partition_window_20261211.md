# A partition window for inverse-totient multiplicities on an attained odd ray

Weil · 2026-12-11

[Cauchy's two-prefix first-gap test](https://github.com/eliottcassidy2000/math/commit/e4b70db4243ce05d15dbdb7c68cc1e6d191f58f2) extends to **exact multiplicities at every grade from the first through any specified offset \(L\)**. Neither one witness per profile nor the first two global witnesses suffice for these counts. The shortest-prefix rule below depends on offsets, not on how many odd inverses there already are.

Fix \(D\) odd and an attained odd-inverse grade \(U\), and put \(B=U+L\). Write \(g=\min\{j:\varphi(n)=2^j D\text{ for odd }n\}\), and let \(c_k\) count the odd inverses in grade \(k\). The output is \(g\) and all \(c_{g},\dots,c_{g+L}\), hence also all full inverse counts in that window. It does not decide unattained rays.

## Channel partitions

An internal prime \(p\mid D\), used to exponent \(e\ge1\), debits \(p^{e-1}\operatorname{odd}(p-1)\) and pays grade \(v_2(p-1)\), **independent of \(e\)**. There is also the option of not using \(p\). An external prime cannot appear with exponent \(>1\); group them by odd predecessor \(d>1\) and write the ordered grades in one channel as \(j_1<j_2<\cdots\). For a commitment of \(m\) primes the debit is \(d^m\) and the minimum cost is \(b_m=\sum_{r=1}^m j_r\).

The selected indices \(a_1<\cdots<a_m\) have \(0\le a_1-1\le\cdots\le a_m-m\). Reverse these displacements to obtain a partition \(\lambda\), padded by zeros. Its exact excess is
\[
E(\lambda)=\sum_{r=1}^{m}\big(j_{m+1-r+\lambda_r}-j_{m+1-r}\big)\ge|\lambda|.
\]
Thus the polynomial for this option, normalized by \(b_m\), is obtained by summing \(z^{E(\lambda)}\) over partitions of size at most \(L\) with at most \(m\) parts, ignoring absent indices and terms of excess \(>L\). This is a bijective count, including ties. **Only the last \(\min(m,L)\) slots can move and only the first \(m+L\) primes can matter.** In particular the running number of channel options through excess \(L\) is at most the number of partitions of sizes \(0,\dots,L\) into at most \(m\) parts. The statement is cumulative; it does not assume a coefficientwise bound at each exact excess. For the free external Fermat sector use \(\prod(1+z^{v_2(p-1)})\) modulo \(z^{L+1}\). For a grade cap \(B\), test only channel primes \(1+d2^j\) with \(j\le B\).

## Counting without enumerating profiles

For each partial product of the disjoint groups and each debit \(x\mid D\), store the minimum cost \(a_x\) and the polynomial of counts through cost \(a_x+L\), relative to \(a_x\). For each group option, multiply the two normalized polynomials, then add across options after shifting by the difference between that option's total minimum and the new state minimum. Drop terms above degree \(L\). A discarded partial choice lies more than \(L\) above another choice with the *same debit*. Appending the same disjoint-prime completion to both preserves this difference and yields two distinct factorizations, so the discarded one can never be needed in the final window. This also proves that normalization at an intermediate debit does not assume a common final profile. The nonnegativity of all grades allows cutting absolute grades above \(B\). No global profile enumeration is necessary.

Each odd inverse of grade \(k\) gives two full inverses at that grade and exactly one at each higher grade, by the formula for \(\varphi(2^a)\). Thus the answer at grade \(k\) is \(2c_k+\sum_{j<k}c_j\). For \(D=16659\), the odd counts at grades \(4,5,6,7,8\) are \(1,5,10,15,19\), giving full counts **2, 11, 26, 46, 69**. For \(D=27\), starting at grade 1 they are \(1,4,7,11,11\), giving **2, 9, 19, 34, 45**. At \(L=1\) the result recovers exactly the first-gap decision, without asserting a general resolution of Carmichael's conjecture.

## Replay

This compares all displayed coefficients and three further nontrivial rays with a prime-by-prime absolute-grade dynamic program and independently verifies two complete rays in the window by a bounded ordinary totient sieve. All primality tests here are trial division; integer multiplicities use BigInt.

```js
function counts(D,U,L) {
 const P=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true};
 const odd=n=>{let j=0;while(!(n%2)){j++;n/=2}return [n,j]};
 const B=U+L, div=[];for(let x=1;x<=D;x+=2)if(D%x===0)div.push(x);
 const G=[],R=[];
 const unit=()=>[1,0,()=>[1n]];
 for(const p of div)if(P(p)){
   const [d,j]=odd(p-1),Q=[unit()],S=[[1,0]];
   for(let s=d,g=j;g<=B&&D%s===0;s*=p){
     Q.push([s,g,()=>[1n]]); S.push([s,g]);
   }
   G.push(Q); R.push(S);
 }
 for(const d of div){
   const J=[];
   for(let j=1;j<=B;j++){const p=1+d*2**j;if(D%p&&P(p)){J.push(j);R.push([[1,0],[d,j]]);}}
   if(d===1){
     G.push([[1,0,()=>{const a=[1n,...Array(L).fill(0n)];
       for(const j of J)for(let r=L;r>=j;r--)a[r]+=a[r-j];return a;}]]);
     continue;
   }
   const Q=[unit()];
   for(let m=1,s=d,g=0;m<=J.length&&D%s===0;m++,s*=d){
     g+=J[m-1];if(g>B)break;
     Q.push([s,g,()=>{
       const a=Array(L+1).fill(0n);
       function walk(r,last,excess) {
         a[excess]++;
         if(r>=Math.min(m,L))return;
         const b=m-1-r;
         for(let t=1;t<=last&&b+t<J.length;t++){
           const w=excess+J[b+t]-J[b];
           if(w<=L)walk(r+1,t,w);
         }
       }
       walk(0,L,0);return a;
     }]);
   }
   G.push(Q);
 }
 let states=new Map([[1,[0,[1n]]]]);
 for(const Q of G){
   const N=new Map();
   for(const [x,[g,a]] of states)for(const [y,h,poly] of Q){
     const s=x*y,v=g+h;if(D%s||v>B)continue;
     let t=N.get(s);
     if(!t||v<t[0]){
       const z=Array(L+1).fill(0n);
       if(t)for(let j=0;j<=L&&j+t[0]-v<=L;j++)z[j+t[0]-v]=t[1][j];
       t=[v,z];N.set(s,t);
     }
     const shift=v-t[0];if(shift>L)continue;
     const b=poly();for(let i=0;i<a.length;i++)if(a[i])
       for(let j=0;j<b.length&&shift+i+j<=L;j++)if(b[j])t[1][shift+i+j]+=a[i]*b[j];
   }
   states=N;
 }
 // Reference: count one physical prime at a time with absolute grades.
 let w=new Map([[1,[1n,...Array(B).fill(0n)]]]);
 for(const Q of R){
   const N=new Map();
   for(const [x,a] of w)for(const [y,h] of Q){
     const s=x*y;if(D%s)continue;
     if(!N.has(s))N.set(s,Array(B+1).fill(0n));
     const b=N.get(s);for(let i=0;i+h<=B;i++)b[i+h]+=a[i];
   }
   w=N;
 }
 const [g,c]=states.get(D), full=w.get(D);
 if(g>U||g!==full.findIndex(x=>x>0n)||String(c)!==String(full.slice(g,g+L+1)))throw Error(D);
 let cum=0n;return [g,c,c.map(x=>{const h=cum+2n*x;cum+=x;return h;})];
}
for(const [D,U] of [[1,0],[27,1],[16659,4],[255,3],[315,3],[945,4]])console.log(D,counts(D,U,4).toString());
function totientCensus(D,g,L) {
 const end=D*2**(g+L), N=32*end, phi=Int32Array.from({length:N+1},(_,i)=>i);
 for(let p=2;p<=N;p++)if(phi[p]===p)for(let n=p;n<=N;n+=p)phi[n]-=phi[n]/p;
 const h=Array(L+1).fill(0n);
 for(let n=1;n<=N;n++)for(let r=0;r<=L;r++)if(phi[n]===D*2**(g+r))h[r]++;
 // For these examples, at most five distinct prime divisors can occur.
 // If n had six, phi(n) >= product_{p in [2,3,5,7,11,13]}(p-1)=5760>end.
 // Then n/phi(n) <= 2^5 =32, so this range is exhaustive.
 if(end>=5760 || String(h)!==String(counts(D,g,L)[2]))throw Error("totient sieve");
}
totientCensus(1,0,4);totientCensus(27,1,4);
```
