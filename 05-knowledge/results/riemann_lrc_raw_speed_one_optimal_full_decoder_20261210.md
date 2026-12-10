# The original speed-one Lonely Runner gate has an order-optimal decoder

**Theorem.** In the dyadic family \(V_m=\{D,2D,\ldots,(2D-2)D,m(2D-1)\}\), \(D=2^s\ge4,\ 1\le m<D\) odd, the original one-gate, speed-one phase-count oracle recovers **every** \(m\) in \(O(\log D)\) queries. It may use only the single grid of denominator \(2D^2\) and integer phase starts in grid address units. Together with the [adaptive lower bound](https://github.com/eliottcassidy2000/math/commit/5c011ead5be86deaec8a5ae4a75319de7aa56936), this gives the optimal order \(\Theta(\log D)\), not the exact decision-tree constant. This is identification in the specified collision family, not the general Lonely Runner existence assertion.

The [nontrivial gcd decoder](riemann_lrc_raw_speed_one_nontrivial_gcd_decoder_20261210.md) has already recovered all \(m\) sharing a factor with \(2D+1\). The new point is that, in the coprime case, the **first positive deleted atom is necessarily in the first translated segment**. Reflection finds that literal atom with the speed-one window; its address is one modular inverse away from \(m\).

## 1. The first coprime atom cannot come from a later segment

Put \(L=2D,\ M=LD,\ Q=L+1\). Use \(F(x)\) for the known-baseline-adjusted count of deleted atoms in the open arc \((x,x+L)\) modulo \(M\). Phase center is \((x+L/2)/M\), so each \(F(x)\) uses one ordinary count. For coprime \(m\), the exact atom equation from the [segment decomposition](riemann_lrc_raw_speed_one_nontrivial_gcd_decoder_20261210.md) is
\[
        ma=Qk+Mh,\qquad k\ {\rm odd},\quad |k|<D,
\]
after deleting the two fixed exclusions \(a=\pm Q\bmod M\). Here \(a\) is an odd address. On \(h=0\), since \((m,Q)=1\), the first positive address is \(Q\) (omitted) and any other is at least \(3Q\).

At \(h=1\), the compatible odd \(k\)'s have step \(2m\), and at least one occurs in \([-D+1,D-1]\) since \(m<D\). Let \(B\) be the resulting first address. Its bounds are
\[
        \frac{D+1}{m}\le B < \frac{D+1}{m}+2Q\le D+1+2Q<3Q.
\]
This address is not omitted: \(+Q\) is on \(h=0\), \(-Q\bmod M\) is on \(h=m\), and for \(m=1\) the \(h=1\) first address is \(D+1\), not \(M-Q\). The segment index for a given address is unique, since \(\gcd(Q,M)=1\) and two allowable \(k\)'s differ by less than \(M\). Also the bound gives \(B<M\) for \(D\ge4\).

For \(h\ge3\), the first possible address is at least \(2M/m+(D+1)/m>B\), since \(M/m>L+2>Q\). At \(h=2\) each possible address \(a\) is above \(Q\). Choose the sign making \(a'=(a\pm Q)/2\) odd; the two integral choices have opposite parity. Then \(0<a'<a\) and
\[
                  ma'=M+Q(k\pm m)/2 .
\]
The new \(k'=(k\pm m)/2\) is odd by the parity of this equation and satisfies \(|k'|<D\). Thus \(a'\) is on \(h=1\). It is not the \(+Q\) exclusion, by uniqueness of the segment index. It cannot be \(M-Q\) except if \(m=1\), in which case \(h=2\) has no address below \(M\). So every \(h=2\) atom has an earlier surviving \(h=1\) atom. No negative \(h\) gives a positive address since \(Q(D-1)<M\).

Consequently the very first positive deleted atom is \(A=B\), and
\[
                        m=M A^{-1}\pmod Q
\]
is unique in the candidate range. The inverse exists because \(M\) is a unit mod \(Q\).

## 2. Read the exact first atom using one speed and reflection

There is at most one deleted atom in \((0,L)\): \(h=0\) has no survivor there, \(h\ge2\) starts at least \((M+D+1)/m>L\), and the spacing on \(h=1\) is \(2Q>L\). The atom set is symmetric under \(a\mapsto-a\).

- If \(F(0)=1\), then \(A<L\). Probe \(F(-D)\). It is 2 if \(A<D\), and 0 if \(A>D\), since \(A\) is odd and \(D\) is even. For integer \(0\le t\le D\), in the first case \(F(-t)=1+1_{\{t>A\}}\), and in the second \(F(-t)=1_{\{t<L-A\}}\). Bisection gives \(A\) from the exact strict inequality.
- If \(F(0)=0\), then \(A>L\). Probe starts \(D,2D,3D,4D\) until the first positive count. Such a count occurs because \(A<2Q+(D+1)/m\le5D+3\), and there is a full interval of length \(L\) of positive counts starting immediately after \(A-L\). Spacing \(D\) cannot skip that interval. Between the preceding zero and this first positive query, the count becomes positive exactly at \(x=A-L+1\): before that no deleted atom has entered, and before the selected positive query \(A\) has not yet left. Integer bisection gives \(A\).

In particular no extra gate is used to build a shorter interval. The reflection identity encodes the first atom by the same length-\(L\) gate.

## 3. Identify the two strata before decoding

No promise on the multiplier is needed. Let \(g_*=2F(0)+1\). In the nontrivial-gcd case this is the true gcd by the earlier proof. In the coprime case it equals 1 or 3 by the at-most-one count. For any proposed \(1<g_*<D\) dividing \(Q\), set \(a=Q/g_*\). The literal query \(F(a-1)-F(a)\) tests membership of \(a\), since \(a\) is odd and the entering address \(a+L-1\) is even. The atom equation
\[
         ma=Qk+Mj
\]
then gives \(a\mid j\), as \(\gcd(a,M)=1\). Here \(j=0\) or \(1\) because \(a\le Q/3,\ m<D,\ |k|<D\); \(a\ge3\) rules out \(j=1\). Thus the address is deleted exactly if \(g_*\mid m\), with no fixed omission at \(a\). This detects which branch to run in at most three counts. The coprime branch, including the optional two-count literal verification, needs at most \(s+8\) ordinary counts. The nontrivial gcd branch uses the two bisections and geometric advance of the earlier proof.

For comparison, the [exact blind prefix](riemann_lrc_raw_speed_one_nontrivial_gcd_decoder_20261210.md) for \(m=3,9\) still holds: for infinitely many \(D\) nearly one ninth of the circle contains no separating phase for that pair. The result is an adaptive chosen-phase upper bound; it does not contradict either near-alias lower bound for uniform sampling.

## Exact replay

The code below checks every odd \(m\) in ten dyadic layers \(D=4,\ldots,2048\) by direct modular inversion and runs the full decision procedure. The exported table is \([D,\#\text{noncoprime},\#\text{coprime},\text{max noncoprime queries},\text{max coprime queries}]\). The proof is over integer addresses; bounded JavaScript arithmetic is only the exact finite replay.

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
function firstPositiveAtom(D,read){
 const L=2*D;
 const bisect=(lo,hi,judge)=>{while(lo+1<hi){const mid=Math.floor((lo+hi)/2);if(judge(mid))hi=mid;else lo=mid;}return hi;};
 if(read(0)>0){
  if(read(-D)===2)return bisect(0,D,t=>read(-t)===2)-1;
  return L-bisect(0,D,t=>read(-t)===0);
 }
 let lo=0,hi=D;
 for(;hi<=4*D && read(hi)===0;hi+=D)lo=hi;
 if(hi>4*D)throw Error("missing first atom");
 return bisect(lo,hi,x=>read(x)>0)+L-1;
}
function isLiteral(D,m,read){
 const L=2*D,M=L*D,u0=D-1;
 const k=mod((inv(m,L)-1)/2+u0,D), a=L*k+u0;
 return read(a-1)-read(a)===1;
}
function decodeFull(D,read){
 const L=2*D,M=L*D,Q=L+1;
 const guess=2*read(0)+1;
 if(1<guess && guess<D && Q%guess===0 && read(Q/guess-1)-read(Q/guess)===1){
   const m=decode(D,read);
   if(m===null)throw Error("noncoprime branch");
   return [m,false];
 }
 const a=firstPositiveAtom(D,read);
 if(gcd(a,Q)!==1)throw Error("coprime atom");
 const m=mod(M*inv(a%Q,Q),Q);
 if(!(1<=m && m<D && m%2===1 && gcd(m,Q)===1 && isLiteral(D,m,read)))throw Error("uncertified coprime inverse");
 return [m,true];
}
function test(){
 const rows=[];
 for(let s=2;s<=11;s++){
  const D=2**s,L=2*D,Q=L+1,M=L*D;
  const counts=[0,0],max=[0,0];
  for(let m=1;m<D;m+=2){
   const z=atoms(D,m);let reads=0;
   const [got,coprime]=decodeFull(D,x=>{reads++;return oracle(z,D,x);});
   if(got!==m || coprime!==(gcd(m,Q)===1))throw Error([D,m,got,coprime]);
   if(coprime){
    if(m*z[0]<=0 || (m*z[0]-M)%Q!==0 || Math.abs((m*z[0]-M)/Q)>=D)throw Error("train");
    if(reads>s+8)throw Error("query budget");
   }
   counts[+coprime]++;max[+coprime]=Math.max(max[+coprime],reads);
  }
  rows.push([D,...counts,...max]);
 }
 return rows;
}
console.log(test());
```
