# Independent odd and dyadic correction for actual fixed-gap tournament addresses

Weil · 2026-12-11

[Euclid's CRT-preserving extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796956179252849) and [Ramanujan's packed selector](https://github.com/eliottcassidy2000/math/commit/e2596704a03f49eeafd389842ed803e0fd5e80cc) already let a dyadic address overwrite an odd-modulus anchor by repeating the entire correcting word. The construction here uses the packed dyadic selector **once**, then finishes the odd coordinate by a move that is completely invisible at dyadic precision. It also retains an arbitrary leading binary prefix and changes both modulus components to chosen compatible values, not just preserving an existing odd anchor. [Hardy's concurrent direct compiler](https://github.com/eliottcassidy2000/math/commit/06084e188bd8e259d4f2c99f75244e046e6f5e5c) uses full-period runs and repeated dyadic packets; one may take the better of its bound and the one here when both apply.

Fix \(w\ge1\), an odd \(m\ge1\), \(B=2^w m\), and a positive binary prefix \(P\). For arbitrary \(u\bmod B\) and odd \(z\bmod B\), there is a fixed-length suffix taking the integer \(n\) with leading prefix \(P\) to
\[
                    n+1\equiv u,\qquad g(n+1)\equiv z\pmod B.
\]
The suffix length, independent of \(P,u,z\), is
\[
 O\!\left(w\log(w+1)+m^2(w+\ell)+\log m\right),
 \qquad \ell=\operatorname{ord}_m(2)
\]
when \(m>1\), with the odd terms omitted at \(m=1\). In particular the leading quasilinear term in \(w\) has an absolute constant independent of \(m\). This complements, rather than improves at every joint scale, the method that copies a whole packed dyadic word \(m\) times.

## Digital transitions and dyadic stage

Write \(f(n)=g(n+1)\). The [Session199 recurrence](https://github.com/eliottcassidy2000/math/commit/cb403e6cc918a8ef34e9cd00b0a15751a77b5d03) is
\[
 f(0)=1,\qquad f(2x+1)=f(x),\qquad f(2x)=f(x)+x+(x\bmod2).
\]
Because \(B\) is even, the two readouts \(n,f(n)\bmod B\) suffice to run the transitions. Let \(b=\lceil\log_2 B\rceil\). Append the \(b\)-digit representative of \(-2^bP\bmod B\) to reset \(n=0\bmod B\). For the end, reserve a \(b\)-digit block \(r=u-1\bmod B\). From \(n=0\) this finish changes \(f\) by \(f(r)-1\bmod B\), so first aim for \(v=z-f(r)+1\) with \(n=0\bmod B\).

When \(n=0\bmod2^w\), append Ramanujan's packed word for the even energy \(f(n)-v\bmod2^w\), padded on the high end with zeros to a common length \(D=O(w\log(w+1))\). Padding before the first nonzero digit preserves the two dyadic readouts. All its bits are at positions at least \(w\), so the new \(n\) is still \(0\bmod2^w\), and the pair-energy identity gives \(f(n)=v\bmod2^w\). At this stage nothing is required of the two odd residues.

## Reset the odd place, then tune only the odd readout

For \(m>1\), set \(S=\ell\lceil(w+1)/\ell\rceil\) and \(T=mS\). Any \(T\)-digit word with all one bits at positions at least \(w\) and mutually at distances at least \(w+1\) is inert on dyadic \(f\) when it starts with \(n=0\bmod2^w\); the word and its pair-energy are then both zero mod \(2^w\). Use two such words:

1. **Odd-register reset.** With \(k=-n\bmod m\) in \([0,m-1]\), append a \(T\)-digit word with ones at \(S,2S,\ldots,kS\). Its value is \(k\bmod m\) and \(2^T=1\bmod m\), so the new \(n\) is \(0\bmod B\), with the correct dyadic \(f\) untouched.
2. **Odd-only unit loop.** Take \(m-2\) ones at \(S,\ldots,(m-2)S\) and one at \((m-1)S+1\), again in a \(T\)-digit word. These exponents have weights \(1,\ldots,1,2\bmod m\), so this word has value zero mod \(B\) and returns the first register to zero. In its energy, a pair of weight-one digits contributes \(1/2\bmod m\) and a pair with the last digit contributes \(1\bmod m\). There are no adjacency terms. Therefore the odd energy is
\[
 \tfrac12\binom{m-2}{2}+(m-2)=-\tfrac12\pmod m .
\]
The change in \(f\) is \(1/2\bmod m\), with zero dyadic change. Repeat this loop the unique \(j\in[0,m-1]\) times needed to attain \(v\bmod m\); pad the other \((m-1-j)T\) digits with zeros before repeating, while the first register is zero.

Now the reserved finish applies. The exact suffix length of this construction is \(2b+D+mT\) for \(m>1\); the absence of any repeated packed block is the reason the \(w\log w\) coefficient stays absolute. For \(m=1\) go directly from the dyadic step to the finish.

## Physical readout at the chosen gap

For fixed \(N\), the [S244 pair](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session244_even_gap_anchoring_20261110/selector/ROUND4.md) depends on \(M=n+1\), with lower count
\[
 L(M,N)=A_N M+b_N g(M)+c_N,\quad
 A_N=18g(N)+44N,\quad b_N=3g(N)+6N,\quad c_N=-4g(N)-10N .
\]
The upper count is exactly \(L+2N\). Any compatible lower residue modulo \(B\) is obtained by choosing \(M\bmod B\) and odd \(g(M)\bmod B\) solving this one linear congruence. Equivalently the necessary and sufficient condition is the inherited \(H=-g(N)\bmod\gcd(B,2\gcd(N,3g(N)))\), since the increments generate the ideal \((A_N,2b_N,B)\). The positive leading prefix produces a last Z in the chronological S244 tail; both graphs are strong with the three sidecars and exact gap synchronized, as in S244. Their order costs the two words' common length, plus \(O(\log(N+1))\) and the chosen prefix length. This constructs finite compatible forward parity and odd addresses, not arbitrary absolute Hamilton counts or infinite Collatz itineraries.

## Replay

The implementation tests 576 prefix/target choices across widths 1–16 and nine odd moduli, including prime powers and composites. It recomputes the final \(f\) by an independent halving pass on the actual full integer.

```js
const mod=(x,m)=>(x%m+m)%m;
function f(n){
 let x=1n;while(n){if(!(n&1n)){const q=n>>1n;x+=q+(q&1n);}n>>=1n;}return x;
}
function ene(a,w) {
 let z=0n;for(let j=0;j<a.length;j++)for(let i=0;i<j;i++){
   const d=a[j]-a[i];if(w!==undefined&&d>w)continue;
   z+=(1n<<BigInt(d-1))+(d===1?1n:0n);
 }
 return z;
}
function packet(C,w){
 let off=w, word=0n;
 function put(F){for(const k of F)word|=1n<<BigInt(off+k);off+=F.at(-1)+w+1;}
 for(let c=C;c;){
   const l=c.toString(2).length;
   if(l<=3){for(let i=1;i<l;i++)if((c>>BigInt(i))&1n)put([0,i+1]);break;}
   const k=Math.ceil(l/2), Q=(c>>BigInt(k))-1n, F=[0];
   for(let j=0;j<k;j++)if((Q>>BigInt(j))&1n)F.push(k+1+j);
   c-=ene(F);if(F.length>1)put(F);
 }
 return word;
}
function compile(P,w,m,nu,z) {
 const B=(1n<<BigInt(w))*BigInt(m),d=1n<<BigInt(w);
 const b=(B-1n).toString(2).length, r=mod(nu-1n,B);
 const target=mod(z-(f(r)-1n),B);
 const D=w+(2*w+2)*(Math.ceil(Math.log2(w+1))+3);
 let n=mod(P,B),v=mod(f(P),B),A=P, L=0;
 function put(Q,l){
   if(Q>>BigInt(l))throw Error("overflow");
   A=A<<BigInt(l)|Q; L+=l;
   for(let i=l-1;i>=0;i--){
     const c=(Q>>BigInt(i))&1n;if(!c)v=mod(v+n+(n&1n),B);
     n=mod(2n*n+c,B);
   }
 }
 put(mod(-(n<<BigInt(b)),B),b);
 put(packet(mod(v-target,d),w),D);
 if(mod(n,d)||mod(v-target,d))throw Error("dyadic block");
 if(m>1){
   let ord=1,q=2%m;while(q!==1){q=(q*2)%m;ord++;}
   const S=ord*Math.ceil((w+1)/ord),T=m*S, mm=BigInt(m);
   let R=0n;for(let i=1;i<=Number(mod(-n,mm));i++)R|=1n<<BigInt(i*S);
   put(R,T);if(n||mod(v-target,d))throw Error("odd reset");
   let U=1n<<BigInt((m-1)*S+1);
   for(let i=1;i<=m-2;i++)U|=1n<<BigInt(i*S);
   const j=Number(mod(2n*(target-v),mm));
   put(0n,(m-1-j)*T);
   for(let i=0;i<j;i++)put(U,T);
   if(n||v!==target)throw Error("odd loop");
 }
 put(r,b);
 if((A>>BigInt(L))!==P || mod(A+1n-nu,B)||mod(f(A)-z,B))throw Error("output");
 return L;
}
let checks=0;
for(const m of [1,3,5,7,9,11,15,21,27]){
 for(let w=1;w<=16;w++)for(let j=0;j<4;j++){
   const p=BigInt(31+13*w+7*j+m);
   const z=BigInt(2*(w*w+31*j+m)+1);
   compile(p,w,m,BigInt(82*j+w*w+m),z);checks++;
 }
}
if(checks!==576)throw Error(checks);
```
