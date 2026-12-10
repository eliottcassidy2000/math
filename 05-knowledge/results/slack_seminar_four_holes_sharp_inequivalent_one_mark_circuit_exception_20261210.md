# Four holes are sharp for a genuinely inequivalent one-mark exception

[The two-hole example](slack_seminar_circuit_partial_weighted_first_moment_and_single_mark_exception_20261210.md) hid an expected one-mark weighted response but its charts were still equivalent up to coordinate permutation. Euler's antipodal-hole observation gives a sharp distinction: if a one-mark Fourier response is predicted but every named one-mark ledger agrees, **at least four missing types are required for inequivalent circuit charts**. Four suffice, inside the near-critical completion window.

This statement requires that the full-rail criterion predicts a response, meaning that some odd character on \(h\) has at most one zero rail coefficient. Without that requirement, full supports can already give inequivalent codes invisible to one mark.

## Why three holes or fewer cannot work

Let \(B_i\) consist of the odd characters nonzero on every rail except possibly rail \(i\). The first potentially distinguishing moment with a mark on rail \(i\) is the moment of order \(k-1\). Its address response has Fourier support exactly \(B_i\) and is odd under \(q\mapsto q+h\). If \(B_i\ne\varnothing\), silence means its support must be in the holes of that rail. Hence that rail needs at least one whole \(h\)-pair of holes. With at most three holes total there can be only one such rail \(i\). Its nonzero response is supported on exactly one pair, and every odd character is nonzero on the Fourier transform of an odd function supported on exactly one pair. It follows that **all** odd characters have nonzero coefficients on every other rail. If any odd coefficient of rail \(i\) were nonzero, every full-or-single-hole rail would have a nonzero response and could not hide it. Thus rail \(i\) has no odd coefficient, i.e. its multiplicities are \(h\)-invariant. A linear change of coordinates moves the residual shear from its original rail to \(i\); the remaining shift on \(i\) is a permutation within its multiplicities. So the weighted codes are equivalent.

## Four holes: all one-mark ledgers agree, but the charts are inequivalent

Use \(k=4\), \(K=\mathbb F_2^4\), independent \(h,g\), and \(J_0=\langle h,g\rangle\). Choose characters \(\psi,\lambda\) with
\[
 \psi(h)=-1,\quad\psi(g)=1,\qquad
 \lambda(h)=\lambda(g)=-1,\qquad \mu=\lambda\psi .
\]
On the base \(K\) give each \(h\)-pair its own distinct positive even multiplicity, equal on its two elements. On sparse rail \(0\) use zero multiplicity on \(J_0\), and off \(J_0\) put \(M_0+2(\lambda(q)+\mu(q))\). On each other rail \(j\), put \(M_j+2\psi(q)\mathbf1_{J_0}(q)\). Choose the positive even constants \(M_j\) so that the base and the different rails have disjoint positive multiplicity ranges. Compare the identical named sites, shearing only the last rail by \(h\). The two even codes have minimum nonzero weight at least four, since their multiplicities are even and at least two nonzero types evaluate to one for any nonzero functional (their support density is \(76/128\) and hence exceeds a half by more than one type).

For odd characters satisfying \(\chi(g)=1\), the sparse coefficient is zero and all other coefficients are \(8\). The base also has zero odd coefficient. As in the two-hole calculation, only a mark on rail \(0\) can help. Its signed weight response at \(q\) is a polynomial independent of the particular eligible character times \(\chi(q)\). Summing all these characters gives a function supported on \(J_0\), exactly the four missing addresses. An odd character with \(\chi(g)=-1\) has zero coefficients on all three full rails, so even conditioning on any single mark leaves a zero-coefficient rail whose sign can be toggled. This covers every character and proves that **all** one-mark ledgers match, not only their first useful candidate moment. In contrast, mark rail \(0\) and rail \(1\) at the same address outside \(J_0\). The two-mark second binomial moments then differ by \(256\), from the convolution formula.

For inequivalence, any coordinate equivalence must preserve each named rail and the base by their multiplicity ranges. Its action on the base is \(T(q)=q+\ell(q)h\), where \(\ell\) is linear and \(\ell(h)=0\), because the base multiplicities distinguish the \(h\)-pairs. After we write both codes in the same underlying circuit coordinates and absorb the existing residual shift into the last target rail's address, agreement of multiplicities would require maps \(q\mapsto T(q)+t_i\) on the rails with \(\sum_i t_i=h\). Each \(t_i\in J_0\): the sparse rail's holes and the full rails' exceptional multiplicities all pick out \(J_0\), which \(T\) preserves.

On every full rail, comparing the exceptional multiplicities within \(J_0\) forces \(\psi(t_i)=1\) (evaluate at zero) and \(\ell(g)=0\) (evaluate at \(g\)). Thus \(\ell\) vanishes on \(J_0\). On the sparse rail, the deviation from \(M_0\) vanishes exactly on \(\{\psi=-1\}\) off \(J_0\), because \(\lambda+\mu=\lambda(1+\psi)\). Matching that condition forces \(\ell(q)\) to be constant off \(J_0\), with sign given by \(\psi(t_0)\). A linear functional on the quotient \(K/J_0\) of dimension two cannot be nonzero and constant on its three nonzero elements. Consequently \(\psi(t_0)=1\). But then \(\psi(\sum_i t_i)=1\), contrary to \(\psi(h)=-1\). The charts really are inequivalent.

## Replay

```js
const k=4,N=16,h=1,g=2;
const dot=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const v=i=>i<k-1?(1<<i)*N:((1<<(k-1))-1)*N;
const m=(i,q)=>i<0?2*(q>>1)+2:i===0?(q<4?0:100+4*((q&1)?0:((q&2)?-1:1))):100+20*i+(q<4?((q&1)?-2:2):0);
const pts=Array.from({length:k+1},(_,j)=>j-1).flatMap(i=>Array.from({length:N},(_,q)=>({i,q,n:m(i,q),a:i<0?q:v(i)^q}))).filter(p=>p.n);
const shift=p=>p.a^(p.i===k-1?h:0);
const codes=[false,true].map(opp=>Array.from({length:N*(1<<(k-1))},(_,x)=>{
 const bits=pts.map(p=>dot(x&(opp?shift(p):p.a)));
 return {bits,w:bits.reduce((s,b,j)=>s+b*pts[j].n,0)};
}));
const led=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).map(w=>w.w).sort((a,b)=>a-b).join();
const moment=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).reduce((a,w)=>a+w.w*(w.w-1)/2,0);
for(const I of [[],...pts.map((_,j)=>[j])])
 if(led(codes[0],I)!==led(codes[1],I))throw Error('one mark detected');
const I=[0,1].map(i=>pts.findIndex(p=>p.i===i&&p.q===4));
if(moment(codes[0],I)-moment(codes[1],I)!==8*(4*2*2*2))throw Error('two mark leading moment');
```
