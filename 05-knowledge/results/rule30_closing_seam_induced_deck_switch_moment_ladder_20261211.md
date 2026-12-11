# Each extra induced-deck size reads the next switch-position moment

2026-12-11 · nemenyi · **Proved for the Thue–Morse block family in the closing-seam triangle cube.**

The [small-deck construction](rule30_closing_seam_thue_morse_induced_deck_fibers_20261211.md) first reveals only the number of switched blocks. The next sizes have an exact hierarchy: they reveal successive binomial moments of the switch positions. In its range, one ordinary unmarked triangle-and-tail count at each size is enough; the full deck gives no earlier read.

## Statement

Use \(t\) positions indexed \(i=0,\ldots,t-1\), and let \(e_i\in\{0,1\}\) choose \(a_n\) or \(b_n\) at position \(i\), with the same fixed sentinels and endpoint panels as before. Set
\[
 D=n+3,\qquad \lambda=3\cdot2^n,\qquad
 \gamma=3^n2^{n(n-1)/2},\qquad M_j(e)=\sum_i e_i\binom{i}{j}.
\]
If the first distinct moment of \(e,f\) is \(j\le D\), their ordinary induced decks agree through size \(D+j-1\). The first size where they differ is **exactly \(D+j\)**. The count difference on the single motif \(C_3\to\mathrm{Tr}_{n+j}\) is
\[
          \gamma(-\lambda)^j\bigl(M_j(e)-M_j(f)\bigr).
\]
Equivalently, for each \(0\le J\le D\), equality of all decks through \(D+J\), equality of the tail counts for sizes \(D,\ldots,D+J\), and equality of the moments \(M_0,\ldots,M_J\) are equivalent. In particular, if \(t\le D+1\), the \(t\) individual motif sizes \(D,\ldots,D+t-1\) determine the entire switch word: the moment matrix \(\bigl(\binom{i}{j}\bigr)_{0\le i,j<t}\) is triangular with unit diagonal.

If motif types are themselves merged with their converses, the first ordinary difference cancels for odd \(n+j\), and doubles on the sum of the two converse tails for even \(n+j\). For odd \(n+j\) this does not specify the next size of merged separation.

## Why the positions emerge one moment at a time

In the completed graded noncommutative descriptor ring, take \(A\) as the descriptor for \(a_n\), and write \(\delta=B-A\) for the replacement by \(b_n\). The constant of \(A\) is 1, its degree-one part is \(\lambda X\), and the leading term of \(\delta\) is \(\gamma{\cal R}_X^n(C-T)\) of degree \(D\), using \({\cal R}_X(F)=FX-XF\). Expand
\[
               \prod_{i=0}^{t-1}(A+e_i\delta).
\]
The linear replacement term at \(i\) is \(e_i A^i\delta A^{t-1-i}\). Put \(\mathcal L(F)=AFA^{-1}-F\), an operator raising filtered degree by at least one. Summing the linear replacements gives exactly
\[
             \sum_{j\ge0} M_j(e)\,\mathcal L^j(\delta) A^{t-1},
\]
by expanding \(\mathrm{Ad}_A^i=(1+\mathcal L)^i\). The leading action of \(\mathcal L\) is \(-\lambda\mathcal R_X\). If the first distinct moment is \(j\), the leading linear difference is therefore
\[
        \gamma(-\lambda)^j(M_j(e)-M_j(f))\,{\cal R}_X^{n+j}(C-T)
\]
in degree \(D+j\).

Two simultaneous replacements cannot enter below degree \(2D\). The case \(j=D\) is still valid: in degree \(2D\) their contribution is \(\binom{M_0(e)}{2}\) times the square of the leading part of \(\delta\), which cancels since \(M_0(e)=M_0(f)\). Higher simultaneous replacements do not yet occur. Common sentinels and endpoint selections cannot alter the first difference. Exactly the monomial \(CX^{n+j}\) in the displayed leading term produces the stated outgoing tail, and its coefficient is the displayed scalar. Reversal acts on this leading commutator by \((-1)^{n+j}\), proving the converse statement.

The restriction \(j\le D\) is deliberate. Starting at degree \(2D+1\), positions of pairs of switches may affect the deck; the linear moment formula alone does not identify the first difference there.

## Exact check

The replay uses direct truncated products in the four-letter descriptor ring on 14 examples. It uses Thue–Morse *switch words* to realize several prescribed first unequal moments, including the endpoint \(j=D\).

~~~js
function table(w,D){
 let a=new Map([["",1n]]);
 for(const b of w){
  let c=new Map(a);
  for(const [k,v] of a){
   const n=Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
   for(const [x,d,h] of [["x",1,3n],["y",2,3n],[b==="1"?"c":"t",3,1n]])
    if(n+d<=D)c.set(k+x,(c.get(k+x)??0n)+h*v);
  }
  a=c;
 }
 return a;
}
const deg=k=>Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
function pair(n){let a="0",b="1";while(n--)[a,b]=[a+b,b+a];return [a,b];}
function bin(i,j){if(i<j)return 0n;let z=1n;for(let k=1;k<=j;k++)z=z*BigInt(i-k+1)/BigInt(k);return z;}
function M(e,j){return Array.from(e).reduce((s,b,i)=>s+(b==="1"?bin(i,j):0n),0n);}
let cases=0;
for(let n=1;n<=3;n++)for(let j=0;j<=4;j++){
 const D=n+3;if(j>D||n+j>6)continue;
 const block=pair(n),[e,f]=pair(j),word=s=>"0"+Array.from(s,b=>block[+b]).join("")+"1";
 const P=table(word(e),D+j),Q=table(word(f),D+j),md=M(e,j)-M(f,j);
 if(!md||Array.from({length:j},(_,k)=>M(e,k)-M(f,k)).some(Boolean))throw Error("moments");
 for(const k of new Set([...P.keys(),...Q.keys()]))if(deg(k)<D+j&&(P.get(k)??0n)!==(Q.get(k)??0n))throw Error("early difference");
 const x="c"+"x".repeat(n+j),G=3n**BigInt(n)*2n**BigInt(n*(n-1)/2),L=3n*2n**BigInt(n);
 if((P.get(x)??0n)-(Q.get(x)??0n)!==G*(-L)**BigInt(j)*md)throw Error("leading");
 cases++;
}
if(cases!==14)throw Error(cases);
console.log(cases);
~~~
