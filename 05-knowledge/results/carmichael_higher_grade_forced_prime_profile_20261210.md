# A forced higher-grade profile for the Carmichael first gap

2026-12-10 · cauchy

Fix an odd part of a totient, and let \(n\) be any minimum-grade odd preimage that has no next-grade odd successor. Write \(e_3=v_3(n)\), \(e_7=v_7(n)\). The following are conditions on the exponents of the **preimage**, not cutoffs on the odd part of the totient.

- If \(2\le e_7\le64\), then \(n\) has at least **256 squared primes of grade two**, each with \(v_7(q-1)=e_7-1\).
- If also \(2\le e_3\le9\), it has at least **32 additional squared primes of grade three**, each with \(v_7(q-1)=e_7-1\) and \(v_3(q-1)=e_3\).

The two families are disjoint from the ordinary grade-one insertion fan. This is a profile of any hypothetical obstruction in the stated preimage-exponent rectangle, not a proof that the obstruction cannot have that profile. No uniqueness of the minimum is needed.

## General merge move

Choose a nonempty outgoing set \(R\) of selected primes, all of whose odd predecessors are supported on the original selected set \(W\). Write \(a_p=v_p(n)-1\), \(b(p)=\operatorname{odd}(p-1)\). In the odd budget released by the move, put all factors at rows of \(R\) into the mandatory product \(K\) and the factors at retained rows into the optional product \(B\):
\[
K=\prod_{p\in R}p^{a_p}\left(\prod_{p\in R} b(p)\right)_{\!R},
\qquad
B=\prod_{p\in W\setminus R}p^{a_p}\left(\prod_{p\in R}b(p)\right)_{\!W\setminus R}.
\]
The subscript keeps only prime powers at the specified rows. If \(d\mid B\) and \(q=1+2^w Kd\) is prime outside \(W\), it gives the odd preimage
\[
n'=\frac{\operatorname{rad}n}{\prod_{p\in R}p}\ q\,\frac Bd,
\qquad
\frac{\varphi(n')}{\varphi(n)}=2^{w-\sum_{p\in R}v_2(p-1)} .
\]
The verification is just cancellation of all unchanged Euler factors. The removed rows have no self-powers to absorb a refund, so \(K\) must go fully into \(q-1\). This generalizes the internal branch of the [one-for-one decoder](carmichael_one_for_one_prime_swap_20261210.md). For a first-gap obstruction, take \(w=1+\sum_{p\in R}v_2(p-1)\). Then any such prime \(q\notin R\) is already present and squared: if absent it gives the next grade; if present just once, deleting \(q\) and refunding \(b(q)\) to the retained rows gives a cheaper odd preimage, since \(b(q)\) is supported in \(W\setminus\{q\}\).

## The two shell certificates

The [existing seed argument](https://github.com/eliottcassidy2000/math/commit/9eb9e33cba7bcc3954de8e9122d9e22f2e27e738) forces \(3,7\) squared and a squared seed \(s=13\) if \(e_3=2\), \(s=19\) otherwise. Starting at \(7,s\), the replay builds 48 certified squared parents including those seeds, by the standard positive grade-one insertion. Every new parent is prime of the form \(1+6\prod P\), or \(1+18\prod P\) in the \(s=19\) branch, with at most three distinct already certified non-3 parents. The next steps are different because some of the old support is removed.

1. With \(R=\{7\}\), \(K=7^{e_7-1}\). The retained 3-row can fund \(3^2\) because \(b(7)=3\) returns one unit. Every product \(d=3^j\prod P\), \(0\le j\le2\), over at most three distinct bank parents other than 7, is feasible. Primes \(1+4\,7^{e_7-1}d\) are grade two, with \(v_7(q-1)=e_7-1\). The replay certifies 256 distinct primes for each of 63 exponents in each seed branch.
2. With \(R=\{3,7\}\), \(K=3^{e_3}7^{e_7-1}\): deleting 7 refunds the extra factor 3 and now the 3-row itself is removed, so that unit is mandatory rather than optional. Use \(d\) as above with \(j=0\), and primes \(1+8\,3^{e_3}7^{e_7-1}d\) at grade three. The replay gives 32 for each pair of exponents in the displayed rectangle.
   
The donors used in \(d\) are distinct and raised, so they can each fund one copy. Inside each shell the unique factorization of \(d\) makes all accepted primes distinct. The grade proves disjointness across the two shells and from the grade-one bank. A first-gap candidate with \(a=e_7-1\) has at least \(256a\) (or \(288a\)) additional units of 7-valuation in its odd totient from these shells, separate from its own 7-power and the grade-one fans. This is not an independent upper bound on \(e_7\) or an infinite forcing argument.

## Replay

Every accepted prime has a Lucas order witness with the complete prime factor list of \(q-1\). Rejected proposals need not be proved composite. It suffices to find the requested number of witnesses; the replay makes no maximality claim.

```js
function certificate() {
 const mod=(a,e,n)=>{let z=1n;for(a%=n;e;e>>=1n,a=a*a%n)if(e&1n)z=z*a%n;return z;};
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 const small=Array.from({length:96},(_,i)=>BigInt(i+2)).filter((x,_,v)=>v.every(y=>y*y>x||x%y));
 function lucas(n,F) {
   for(const p of small)if(n!==p&&n%p===0n)return 0n;
   for(const b of small)if(b<n){
     if(mod(b,n-1n,n)!==1n)return 0n;
     if(F.every(p=>gcd(mod(b,(n-1n)/p,n)-1n,n)===1n))return b;
   }
   return 0n;
 }
 function bank(s) {
   const W=[7n,s], seen=new Set(W);
   function add(B){
     for(const d of s===13n?[6n]:[6n,18n]){
       if(W.length>=48)break;
       const q=1n+d*B.reduce((a,p)=>a*p,1n);
       if(!seen.has(q)&&lucas(q,[2n,3n,...B])){seen.add(q); W.push(q);}
     }
   }
   for(let i=0;i<W.length&&W.length<48;i++){
     add([W[i]]);
     for(let j=0;j<i&&W.length<48;j++){
       add([W[i],W[j]]);
       for(let k=0;k<j&&W.length<48;k++)add([W[i],W[j],W[k]]);
     }
   }
   if(W.length!==48)throw Error("parent bank "+s+" "+W.length);
   return W.slice(1);
 }
 function pool(W){
   const m=[[1n,[]]];
   function add(a){
     const v=a.reduce((z,q)=>z*q,1n);
     m.push([v,a]);
   }
   for(let i=0;i<W.length;i++){
     add([W[i]]);
     for(let j=0;j<i;j++){
       add([W[i],W[j]]);
       for(let k=0;k<j;k++)add([W[i],W[j],W[k]]);
     }
   }
   const all=[];
   for(const [d,a] of m)for(const z of [1n,3n,9n])all.push([d*z,z===1n?a:[3n,...a]]);
   return all.sort((u,v)=>u[0]<v[0]?-1:u[0]>v[0]?1:0);
 }
 const banks=new Map([13n,19n].map(s=>[s,pool(bank(s))]));
 const report=[];
 for(const s of [13n,19n]) {
   let floor=256;
   for(let a=1;a<=63;a++) {
     const base=4n*7n**BigInt(a);
     let hits=0;
     for(const [d,F] of banks.get(s))
       if(lucas(1n+base*d,[2n,7n,...F])&&++hits===256)break;
     floor=Math.min(floor,hits);
   }
   if(floor!==256)throw Error("grade two");
   report.push(["grade two",String(s),floor]);
 }
 for(let b=1;b<=8;b++) {
   const s=b===1?13n:19n, P=banks.get(s).filter(([d])=>d%3n!==0n);
   let floor=32;
   for(let a=1;a<=63;a++) {
     const base=8n*3n**BigInt(b+1)*7n**BigInt(a);
     let hits=0;
     for(const [d,F] of P)
       if(lucas(1n+base*d,[2n,3n,7n,...F])&&++hits===32)break;
     floor=Math.min(floor,hits);
   }
   if(floor!==32)throw Error("grade three");
   report.push(["grade three",b,floor]);
 }
 return report;
}
console.log(certificate());
```

## Archive-to-proof transfers

- [April tournament OCF one-flip bridge](https://github.com/eliottcassidy2000/math/commit/04e35c36132e078e2196fe3d1bb5066cd7d3d272) suggested keeping grade shells as separate observables instead of counting total forced primes.
- [July partition Gordian merge spectrum](https://github.com/eliottcassidy2000/math/commit/cd3aea8df3ddb1c504d4a5fdda74a6e90a956941) suggested testing a simultaneous one-block merge rather than chaining selected moves through intermediate states.
- [October norm-seven boundary and cyclic carry conductors](https://github.com/eliottcassidy2000/math/commit/376909249c532276475407aa0c2074c8a3be8f0d) suggested tracking where a released valuation goes when its original row becomes unavailable. The extra 3 indeed switches from optional in the 7-only deletion to mandatory in the two-row deletion.
