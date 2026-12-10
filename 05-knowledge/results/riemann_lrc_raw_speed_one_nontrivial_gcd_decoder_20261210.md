# The original Lonely Runner phase gate decodes the nontrivial gcd stratum

**Follow-through.** The [full decoder](riemann_lrc_raw_speed_one_optimal_full_decoder_20261210.md) now closes gcd one as well, proving optimal logarithmic query order for the entire dyadic family. This note still supplies the nontrivial-gcd step and the exact blind prefix.

**Result.** In the [dyadic Lonely Runner census family](riemann_lrc_linear_size_grid_ambiguity_classes_20261210.md), the original **one-gate, speed-one** oracle determines every \(m<D\) with \(\gcd(m,2D+1)>1\) using \(O(\log D)\) selected phases. No promise on the hidden \(m\) is required: the procedure either returns the exact multiplier or correctly reports that \(\gcd(m,2D+1)=1\). The latter stratum is not decoded here. This extends the [earlier divisor-subfamily decoder](riemann_lrc_speed_one_uniform_phase_near_aliases_20261210.md) in a different direction; it is not a result about the existence assertion of the [Lonely Runner conjecture](https://www.sciencedirect.com/science/article/pii/S0095895697917706).

There is also an exact locality obstruction. For \(D=2^s\), \(s\ge4\) and \(s\equiv0,4\pmod6\), \(m=3\) and \(m=9\) give identical responses for every phase start in an interval asymptotic to \(1/9\) of the whole phase circle. The first distinguishing phase can nevertheless be placed explicitly. This is different from the earlier uniform-random near aliases.

## 1. Convert a deletion into a train with a fixed spacing

Use the notation \(L=2D,\ M=LD,\ n=L-1\). At grid denominator \(M\), subtract the known common contribution to get the count \(F_m(x)\) of deleted atoms at integer addresses \(a\) in the open circular arc \((x,x+L)\). A chosen integer start \(x\) corresponds to the original gate centered at \((x+L/2)/M\). The common grid baseline and its sign are as in the [census note](riemann_lrc_linear_size_grid_ambiguity_classes_20261210.md). Start with all odd atoms at signed residues \(|mn a|_M<D\); the two to omit are exactly \(a=\pm(L+1)\bmod M\) by the [single-fibre law](riemann_lrc_one_fibre_bit_decoder_20261210.md) and the identity \(n(L+1)\equiv-1\bmod M\).

Write \(g=\gcd(m,L+1)\), \(u=m/g\), \(Q=(L+1)/g\). The deletion test before those omissions is equivalent to
\[
     ma=(L+1)k+Mj,\qquad |k|<D,\quad k\ \text{odd}.
\]
Since \(\gcd(M,L+1)=1\), \(g\mid j\), giving the exact form
\[
                         ua=Qk+Mh,\qquad h\in\mathbb Z.               \tag{1}
\]
For fixed \(h\), the lattice of allowed addresses has step \(2Q\): the odd \(k\)'s compatible with (1) have step \(2u\), because \(\gcd(Q,u)=1\). Its center is \(Mh/u\) and the addresses lie within \(Q(D-1)/u\) of that center. For \(g>1\) (hence \(g\ge3\)), \(2Q<L\).

The first, \(h=0\), segment at positive addresses is \(Q\) times the odd integers \(1,\ldots,\ell_m\), where \(\ell_m\) is the largest odd integer strictly below \(D/u\). In particular \(\ell_m\ge g\) since \(m<D\). The omitted \(L+1=gQ\) is on this segment. The first possible address on any translated segment is at least
\[
                     T_m=\frac{(g-1)M+D+1}{m}.                       \tag{2}
\]
Indeed \(h\ge1\), and \((L+1)(D-1)=M-D-1\). In particular \(T_m>2L+1\) for \(m\le D-1,\ g\ge3\).

## 2. Recover the spacing, then read the next segment

The single count at \(x=0\) is exactly \((g-1)/2\) for \(g>1\): the in-window atoms are the first segment's odd indices \(1,3,\ldots,g-2\). Neither omitted atom occurs in that window. Thus one query reads \(g\).

Put \(x_0=L+1\). If \(F_m(x_0)=0\), the first segment has nothing after the omitted atom and \(\ell_m=g\). Otherwise \(\ell_m\ge g+2\), so \(m<Dg/(g+2)\). There is no gap in the positive response from \(x_0\) up to \(A_m=Q\ell_m\), the last atom of that segment, because all successive surviving atoms after \(x_0\) are \(2Q<L\) apart. From \(A_m\) until \(T_m-L\) the response is zero. This gap is wide enough to be found geometrically:
\[
   T_m-L > (g-1-m/D)M/m > (4/3)A_m ,
\]
since \(A_m<M/m\) and \(g-1-g/(g+2)\ge7/5\). Starting at \(x_0\), increase the integer start by \(x\mapsto\lfloor4x/3\rfloor\) up to the first zero return; that query is still in the first gap. Integer bisection between the last positive query and the zero query gives \(A_m\), hence \(\ell_m\). Save the zero query \(x_{\rm gap}\) (use \(x_0\) if it was zero).

If \(\ell_m=D-1\), necessarily \(u=1\) and \(m=g\). Otherwise \(u\ge3\). The next segment has center \(C_1=M/u\) and
\[
           |C_1-x_*|\le L,\qquad x_*=L(\ell_m+1)
\]
by the definition of \(\ell_m\). At least one of the starts \(x_*-L,x_*\) belongs to \([C_1-L,C_1]\), where \(F_m\) is positive: the segment has points on both sides of \(C_1\), with spacing \(2Q<L\). To see there are points on each side, the positive and negative ranges of odd \(k\) each have \(D/2\) choices, exceeding \(u\). This segment has neither omitted atom, which are on the segment at zero or its wrap at \(M\).

Neither test start can read the first or the third segment. The first ends before \(C_1/g<C_1-2L\), because \(C_1>gL\). The window preceding the third cannot start until after \(2C_1-C_1/g-L>C_1+L\). Choose a positive test start and bisect against \(x_{\rm gap}\). Between them the response is zero up to and including \(B_m-L\), where \(B_m\) is the first \(h=1\) atom, and positive thereafter. Thus the first positive integer start gives \(B_m\) exactly (add \(L-1\)). Equation (1) now reads
\[
                      uB_m\equiv M\pmod Q,\qquad
                      u\equiv M B_m^{-1}\pmod Q .
\]
Here \(B_m\) is invertible modulo \(Q\) by the first congruence, and \(0<u<Q\), so the single second-segment endpoint recovers \(u\) even when many multipliers share \(\ell_m\). Both bisections and the geometric advance use \(O(\log M)=O(\log D)\) ordinary count queries; there is no speed adjustment or second gate.

## 3. Safely detect the undecoded stratum

Without a promise on \(g\), run the same procedure with range, divisor, and arithmetic checks, and cap the geometric advance at \(M\). Failed checks mean "gcd one". A provisional candidate is checked by two adjacent ordinary counts. Compute its unique deleted address \(a\) in the admissible residue fibre \(D-1\bmod L\); the [fibre congruence](riemann_lrc_one_fibre_bit_decoder_20261210.md) shows that this address alone identifies \(m\) even among *all* candidates. The parity identity
\[
 F_m(a-1)-F_m(a)=1_{\{a\ {\rm deleted}\}}
\]
holds because \(a\) is odd, and the only entering address \(a+L-1\) is even and therefore not a deletion. This tests literal membership without projecting all residue fibres into one count. A provisional candidate with \(g>1\) can never pass this check on a hidden gcd-one input. Conversely the proven recovery gives a passing candidate on every \(g>1\) input. Thus the remaining all-coprime case is isolated exactly, not confused with any decoded member.

## 4. An exact long phase prefix with no information

For \(s\equiv0,4\pmod6\), \(D=2^s\) gives \(3\mid L+1\), \(9\nmid L+1\); this follows either by cycling powers of two modulo 9, or from \(s+1\) odd and not divisible by 3. Both \(m=3\) and \(m=9\) therefore have \(g=3\) and the same \(Q=(L+1)/3\). The \(m=9\) first segment ends at odd index \((D-1)/3\); the \(m=3\) segment is longer. Their first different deleted atom is
\[
                        a_*=\frac{(L+1)(D+5)}9 .
\]
It is after the common omission \(L+1\), and (2) excludes any translated segment at or before \(a_*\) when \(D\ge16\). Thus all phase starts \(0\le x\le a_*-L\) give identical counts. The boundary equality holds because the window is open. The first **integer** start distinguishing them is \(a_*-L+1\), since it admits \(a_*\) and no earlier differing atom. The width of the blind prefix, divided by the circumference \(M\), tends to \(1/9\). For example its endpoints in integer start units are 45 at \(D=16\), 861 at \(D=64\), and 232221 at \(D=1024\).

## Exact replay

The following code verifies every odd hidden multiplier in the eight dyadic layers from \(16\) through \(2048\), comparing the decoder to direct modular inversion and testing the exact boundary of the blind prefix. Small bounded computations here use exact JavaScript integers. The argument itself is over integer addresses and has no floating-point assumption.

```js
function mod(x,m){return (x%m+m)%m;}
function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
function inv(a,M){
 let r0=M,r1=a,s0=0,s1=1;
 while(r1){const k=Math.floor(r0/r1);[r0,r1]=[r1,r0-k*r1];[s0,s1]=[s1,s0-k*s1];}
 return mod(s0,M);
}
function atoms(D,m){
 const L=2*D,M=L*D,w=inv(mod(m*(L-1),M),M), z=[];
 for(let b=1-D;b<D;b+=2){const a=mod(w*b,M);if(a%L!==1 && a%L!==L-1)z.push(a);}
 return z.sort((a,b)=>a-b);
}
function oracle(z,D,x){
 const M=2*D*D,L=2*D;
 return z.reduce((sum,a)=>{const r=mod(a-x,M);return sum+(0<r&&r<L ? 1 :0);},0);
}
function decode(D,read){
 const L=2*D,M=L*D;
 const g=2*read(0)+1;if(g<3 || (L+1)%g!==0)return null;
 const Q=(L+1)/g,x0=L+1;
 let ell=g,aGap=x0;
 if(read(x0)>0){
  let lo=x0,hi=Math.floor(4*lo/3);
  while(hi<M && read(hi)>0){lo=hi;hi=Math.floor(4*hi/3);}
  if(hi>=M)return null;
  aGap=hi;
  while(lo+1<hi){const mid=Math.floor((lo+hi)/2);if(read(mid)>0)lo=mid;else hi=mid;}
  if(hi%Q!==0)return null;ell=hi/Q;
 }
 let m=g;
 if(ell!==D-1){
  if(ell<g||ell>=D||ell%2!==1)return null;
  const xc=L*(ell+1);let hi=xc-L,lo=aGap;
  if(hi<=lo || !read(hi)){hi=xc;if(hi<=lo || !read(hi))return null;}
  while(lo+1<hi){const mid=Math.floor((lo+hi)/2);if(read(mid)>0)hi=mid;else lo=mid;}
  const B=hi+L-1;
  if(gcd(B,Q)!==1)return null;
  m=g*mod(M*inv(B%Q,Q),Q);
 }
 if(m<1||m>=D||m%2!==1||gcd(m,L+1)!==g)return null;
 // Label from the one-fibre law: a = L*k + D-1
 const u0=D-1;
 const inverse=inv(m,L);
 const k=mod((inverse-1)/2+u0,D);
 const a=L*k+u0;
 return read(a-1)-read(a)===1?m:null;
}
function check(){
 const table=[];
 for(let s=4;s<=11;s++){
  const D=2**s,L=2*D,M=L*D; let good=0,bad=0,maxCount=0;
  for(let m=1;m<D;m+=2){
   const g=gcd(m,L+1), z=atoms(D,m); let reads=0;
   const result=decode(D,x=>{reads++;return oracle(z,D,x);});
   if(g!==1){if(result!==m)throw Error([D,m,g,result]);good++;}
   else{if(result!==null)throw Error("wrong certificate");bad++;}
   maxCount=Math.max(maxCount,reads);
  }
  let prefix=null;
  if(s%6===0||s%6===4){
   const z=atoms(D,3),w=atoms(D,9),first=z.find((a,i)=>a!==w[i]);
   const a=(L+1)*(D+5)/9;
   if(first!==a||!(w.find(t=>t>=a)>a))throw Error("prefix atom pair");
   if(oracle(z,D,a-L)!==oracle(w,D,a-L)||oracle(z,D,a-L+1)===oracle(w,D,a-L+1))throw Error("prefix phase");
   prefix=a-L;
  }
  table.push([D,good,bad,maxCount,prefix]);
 }
 return table;
}
console.log(check());
```
