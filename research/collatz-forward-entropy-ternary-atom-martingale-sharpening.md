# An unrestricted forward-history tariff via ternary atom martingales

Status: proved for conditional Haar cylinder measures (equivalently natural densities at fixed finite word depths). Not a pointwise Collatz descent theorem, nor a density bound on infinite divergence.

The forward winner trie in the Plasma discussion keeps actual earlier roots, rather than reselecting an independently favorable residue. The previous forward tariff ([math 911b838](https://github.com/eliottcassidy2000/math/commit/911b8381ed2a99d4ae213234ba5813d5d205fdaf)) used the full cost of pinning p ternary digits. Here we price their actual maximum amplification; crucially we sum over **all** legal inverse histories, not only a finite-lookahead policy. Related archive bridges: [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [two-block endpoint residual](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe), [first-return isolation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f). Plasma source corpus [prescribed histories](https://github.com/plasma-ai/collatz/tree/356812b5f350b4c518d42897b2b8d17495ff7754).

## All-history moment

Choose x=3/8 and independent positive integer gaps e_i with probability (1-x)x^(e_i-1). Write E_i=sum_{j<=i} e_j, E=E_k, and Y_k=sum_{i=1}^k 3^(i-1)2^(-E_i) mod 3^k. Inverting an odd Collatz step gives (2^e y-1)/3; all k inverse integrality conditions together are exactly y=Y_k mod 3^k. Any additional positivity/odd-terminal/unit constraints only reduce the bank. Put rho=x/[3(1-x)]=1/5 and M_p(a)=3^p Pr(Y_p=a), with M_0=1.

For Haar y conditioned on y=a mod 3^p, 0<=p<=k,

  E_y sum_{legal k-gap words} x^E <= rho^k M_p(a),

with equality for the pure integrality bank. Indeed each word has conditional probability 3^(p-k) if it matches the lower p digits, otherwise zero; summing its geometric weight yields the identity. The M_p on Haar residues form a nonnegative mean-one martingale, since Y_(p+1) reduces to Y_p. In particular Pr(sup_p M_p>=K)<=1/K (Ville/Doob). This is a statement about Haar targets, not unconditionally about adaptively selected orbit roots.

## Uniform max atoms

Let m_p=max_a Pr(Y_p=a), m_0=1. Conditioning on the first p gaps gives the remaining q upper digits as a unit affine image of Y_q. Thus m_(p+q)<=m_p m_q.

The following certificate proves m_12 <= (317/500)^12. Set q=9/64. For y divisible by 3 the probability is zero. Otherwise e0=2 if y=1 mod 3, 1 if y=2 mod 3, u=(2^e0 y-1)/3 mod 3^(h-1). Then

  P_h(y)=(1-x)x^(e0-1) S(u),
  S(u)=P_(h-1)(u)+q S(4u+1).

This follows by grouping e=e0+2j. The affine map T(u)=4u+1 is a single cycle modulo 3^(h-1): T^j(0)=(4^j-1)/3, v_3(T^j(0))=v_3(j) by LTE. The integer program below propagates upper bounds along two backward laps, beginning from B/(1-q), with upward rounding at every operation. No floating point probability calculation is needed.

```js
const B=10n**15n;let A=[B];
for(let h=1;h<=12;h++){
 let M=A.length,S=Array(M),u=0,v=(64n*B+54n)/55n;
 for(let i=0;i<2*M;i++){
  v=A[u]+(9n*v+63n)/64n;
  if(i>=M)S[u]=v;
  let w=u-1;while(w<0||w%4)w+=M;u=w/4;
 }
 let G=Array(3*M).fill(0n),max=0n;
 for(let y=1;y<3*M;y++)if(y%3){
  let e=y%3===1?2:1,z=((2**e*y-1)/3)%M;
  G[y]=((e===1?40n:15n)*S[z]+63n)/64n;
  if(G[y]>B)G[y]=B;
  if(G[y]>max)max=G[y];
 }
 if(h===12){
  if(max!==4191324689231n)throw Error('replay');
  if(max*500n**12n>B*317n**12n)throw Error('certificate');
 }
 A=G;
}
```

Write b=317/500=.634. Submultiplicativity, m_s<=1 for the remaining s<12, gives M_p(a)<=b^(-11)(3b)^p, uniformly in every pinned residue.

## Forward history

Fix a physical forward shortcut prefix of length r with p odd shortcuts. Its target has the form y=(3^p n+c)/2^r, hence pins a=c*2^(-r) mod 3^p. Conditional on that dyadic prefix (or any further finite purely dyadic condition) y is Haar in this ternary coset in the CRT limit. A strict leading-slope smaller inverse ancestor requires E<k log_2(3)-p log_2(3)+r. For fixed k,r, slope-decreasing forward prefixes themselves descend for all sufficiently large n; retain p>=r/log_2(3). Require p<=k.

Write L=log_2(3), eta=ln5+L ln(3/8)=.05486032680017... . Markov on the all-word sum gives

  Pr(any eligible inverse history | prefix)
  <= x^(-(kL-pL+r)) rho^k M_p(a)
  <= b^(-11) exp[-eta k+r ln(1/x)+p(ln(3b)-L ln(1/x))]
  <= b^(-11) exp[-eta k+r ln(3b)/L].

The p coefficient is negative. This holds for every fixed dyadic prefix even with a named adversarially bad ternary residue, as long as the remaining ternary digits are not conditioned on. Consequently the union over r<=delta k (and all actually realized forward prefixes), provided delta< L eta/ln(3b)=.135247712119... , is exponentially small in k, up to polynomial factors. This extends the preceding unrestricted .0793186k short-forward window. The 12-trit policy results have different quantifiers: they are not being improved here.

At finite n some equal-slope or affine boundary cases need their carries retained; taking natural densities at each fixed k,r eliminates slope-decreasing forward-prefix exceptions, not an interchange of infinite depth and seed limit. In particular a tiny conditional carrier is not a proof that all starting integers descend. The exact state weight M_p provides a potentially sharper overlap calculation for the reverse-generated prefix trie, and unlike a scalar support count it preserves the actual pinned prefix residue.
