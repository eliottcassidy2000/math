# Rational four-torsion forces a second Paley branch to overflow

The [mandatory-erasure sphere bound](./euclid_paley_free_erasure_ghost_sphere_bound_20261211.md) treats the first \(e+1\) levels as an extra address. That is not sufficient for every optimal-depth obstruction. In the reflected Paley reader, **one lie requires exactly 9 queries at 53, 11 at 181, and 12 at 337**. At all three primes the ordinary and extra-address sphere bounds allow one fewer. The stronger lower bound uses rational four-torsion of a Legendre elliptic curve, not a search of the adaptive tree.

## Two-query necessary inequality

Work over an odd finite field of size \(q\equiv1\bmod4\). Let \(H\ge2e+1\), \(e\ge1\), and write \(W_e(H)=\sum_{j\le e}\binom Hj\) and \(N=(q+1)/2\). Set
\[
 W_1=\frac{NW_e(H)+\binom{H-1}e}{2},\quad
 b=\binom{H-2}{e-1},\quad
 \Delta=\binom{H-2}e-b\ge0.
\]
Every valid \(H\)-query tree must satisfy
\[
 W_1+b+\delta(q)\Delta
  +2\sum_{i=0}^{e-2}2^i\binom{H-3-i}{e-2-i}\ \le\ 2^{H-1},\qquad
 \delta(q)=
 \begin{cases}1&q\equiv1,9\bmod16,\\2&q\equiv5\bmod16,\\0&q\equiv13\bmod16.\end{cases}
\]
The sum is empty at \(e=1\). The last sum charges the continuing compulsory erasures even after the second probe. This is a necessary bound, not a general construction.

Offset zero is never needed: one of its reply branches preserves every candidate with unchanged budget. Normalize a nonzero first squared offset to 1 by dilation. For nonzero squared offset, the total signed sum over all addresses is zero (the full-field hyperbola count plus the zero-address term). Hence either first answer leaves weight \(W_1\). Consider the minus answer; the addresses retaining all \(e\) lies are
\[
\mathcal H=\{A\text{ square, including }0:\chi(1-A)\le0\},\qquad |\mathcal H|=(q+3)/4.
\]

At second squared offset \(s\ne0\), put \(Y=\sum_{A\in\mathcal H}\chi(s-A)\). Since the full read again sums to zero, the absolute difference of the two child weights is \(\Delta|Y|\). The erasure adds \(b+\Delta\) to the child sum if \(s\in\mathcal H\), and \(b\) otherwise. Thus twice the heavier child weight is \(W_1+b+\Delta(\mathbf1_{s\in\mathcal H}+|Y|)\).

If \(s\in\mathcal H\), the parenthesis is at least 1; for \(q\equiv5\bmod16\), \(|\mathcal H|\) is even and removing its unique zero makes \(Y\) odd, so the parenthesis is at least 2. If \(s\notin\mathcal H\), both \(s\) and \(1-s\) are nonzero squares. The character calculation below gives \(Y\equiv(q+3)/4\bmod4\), forcing \(|Y|\ge\delta(q)\). This bounds the heavier child. For every node at depths \(2,\ldots,e\), all original addresses still remain (no more than that number of paid flips can be required), so its offset adds an erasure charge of at least \(\binom{H-1-j}{e-j}\) at depth \(j\). Summing these charges in the heavier child's subtree proves the formula. The minimum binomial claim follows from \(H\ge2e+1\), symmetry of the binomial row, and monotonicity up to its midpoint.

## Four-torsion and the sign sum

For \(s\notin\mathcal H\), let \(E_s:y^2=X(X-1)(X-s)\), with Frobenius trace \(\tau_s=q+1-|E_s(\mathbb F_q)|\). Expand the two indicator functions of \(\mathcal H\) over the full field:
\[
4Y=\sum_X(1+\chi(X)+\mathbf1_{X=0})(1-\chi(1-X)+\mathbf1_{X=1})\chi(s-X)
   =\tau_s+2.
\]
Indeed the two quadratic sums are \(-1\) with opposite signs, the cubic sum contributes \(\tau_s\), the \(X=0\) correction vanishes, and the \(X=1\) contributions give \(2\chi(s-1)=2\).

All differences among \(0,1,s\) are squares. This supplies rational halves of two independent rational 2-torsion points. Explicitly if \(r^2=e_i-e_j,\ t^2=e_i-e_k\), the line \(y=(r+t)(X-e_i)\) meets the cubic in \(X=e_i\) and the double root \(X=e_i+rt\), giving a rational half of \((e_i,0)\). Two independent halves generate a copy of \((\mathbb Z/4)^2\), so \(16\mid |E_s(\mathbb F_q)|\). Now \(4Y=\tau_s+2\) gives the claimed congruence.

## Certified depths

At the first candidate depths \((q,H)=(53,8),(181,10),(337,11)\) with \(e=1\), the first minus branch has weights 125, 505, 1019, against capacities 128, 512, 1024. Its unavoidable second charges are at least 11, 15, 9 respectively. Each overflows. The following exact upper certificates replay whole adaptive trees one bit deeper. The original lookahead also detected other multi-lie failures, but they are not needed for these statements.

~~~js

function search(p,H){
 const N=(p+1)/2,chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<N;i++)chi[i*i%p]=1;
 const all=(1n<<BigInt(N))-1n, P=Array.from({length:N},(_,t)=>{let a=0n,b=0n,z=0n;for(let i=0;i<N;i++){const c=chi[(t*t-i*i+p*p)%p],v=1n<<BigInt(i);if(c>=0)a|=v;if(c<=0)b|=v;if(!c)z|=v;}return [a,b,z]});
 const cnt=Array.from({length:65536},(_,i)=>i?0:0);for(let i=1;i<cnt.length;i++)cnt[i]=cnt[i>>1]+(i&1);
 const pop=a=>{let x=0;while(a){x+=cnt[Number(a&65535n)];a>>=16n}return x};
 let calls=0,seen=new Map(),nodes=0;
 function go(a,b,h){
  calls++;
  if(pop(a|b)<=1)return true;
  if(!h||pop(a)*(h+1)+pop(b)>2**h)return false;
  const key=(a|(b<<BigInt(N)))<<5n|BigInt(h);
  if(seen.has(key))return seen.get(key)!==-1;
  let options=[];
  for(let t=0;t<P.length;t++){
    const [p,m,z]=P[t],c=a&p,d=a&m;
    const y=(b&p)|(a&(m^z)),w=(b&m)|(a&(p^z));
    const cp=pop(c)*h+pop(y),cm=pop(d)*h+pop(w),sz=Math.max(cp,cm);
    if(sz<=2**(h-1))options.push([sz,Math.min(cp,cm),t,c,y,d,w,cp>=cm]);
  }
  options.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);
  for(let [,,t,c,y,d,w,o] of options)if((o?go(c,y,h-1)&&go(d,w,h-1):go(d,w,h-1)&&go(c,y,h-1))){seen.set(key,t);return true;}
  seen.set(key,-1);return false;
 }
 const good=go(all,0n,H);
 let transcript=0;
 function verify(a,b,h){
   transcript++;
   if(pop(a|b)<=1)return;
   const key=(a|(b<<BigInt(N)))<<5n|BigInt(h),t=seen.get(key);
   if(!h||t===undefined||t<0)throw Error("invalid strategy");
   const [p,m,z]=P[t];verify(a&p,(b&p)|(a&(m^z)),h-1);verify(a&m,(b&m)|(a&(p^z)),h-1);
 }
 if(good)verify(all,0n,H);
 return {p,H,good,calls,states:seen.size,transcript};
}

for(const [q,h,n] of [[53,9,431],[181,11,1761],[337,12,3597]]){
 const a=search(q,h);
 if(!a.good||a.transcript!==n)throw Error(JSON.stringify(a));
 console.log(a);
}
~~~
