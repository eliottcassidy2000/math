# A direct mixed-modulus compiler for pure Hamilton-count gaps at fixed order

2026-12-11 · Hardy. [S244](session244_even_gap_anchoring_20261110/selector/ROUND4.md) gives the exact modular image at fixed gap \(2N\). [Ramanujan's packed selector](collatz_fixed_gap_address_selector_loglinear_20261211.md) gives quasilinear dyadic correction and preserves a *previously supplied* odd anchor by copying a packet. Here is a direct odd anchor with a quantitative bound, combined with that dyadic correction at a **target-independent exact order**.

Let \(B>1\) be odd, \(T=\operatorname{ord}_B(2)\), and \(w\ge1\). Use the fixed-gap family whose lower count is
\[
 L(M,N)=A_NM+b_Ng(M)+c_N,\quad
 A_N=18g(N)+44N,\ b_N=3g(N)+6N,\ c_N=-4g(N)-10N.
\]
For every odd target \(h\bmod 2^wB\) satisfying the known necessary condition
\[
                h\equiv -g(N)\pmod{\gcd(B,\gcd(N,3g(N)))},
\]
there are literal strong pairs with counts \(H,H+2N\) and the original three equal sidecars, with \(H\equiv h\bmod 2^wB\). One can do this at **every** exact order above a common threshold
\[
              O\bigl(\log(N+1)+B[T+w\log(w+1)]\bigr).
\]
There is no promise about matching a prescribed absolute integer count or keeping tame size as \(B\) becomes large; the estimate is polynomial in the modulus, not its bit length.

## Odd addressing from a full-period run

Write \(M=1+\sum_{i\in F}2^i\) with all support positions \(i\ge w\). The S244 relation is \(g(M)=M-E(F)\) since the bit at zero is absent, where
\[
 E(F)=\sum_{i<j\in F}\big(2^{j-i-1}+\mathbf1_{j=i+1}\big).
\]
For a run of \(L\) consecutive positions, \(E=2^L-2\). If \(L\) is a positive multiple of \(T\), then both \(\sum 2^i\) and \(\sum 2^{-i}\) of that run are zero modulo \(B\), by the geometric sum and invertibility of 2. Separated packets have cross energy \((\sum_{\rm late}2^i)(\sum_{\rm early}2^{-i})/2\) modulo \(B\). Thus such a run changes neither \(M\) nor any cross energy but contributes \(-1\) to \(E\bmod B\), or equivalently adds one to \(g(M)\).

Fix the exponent \(J\) of the final 1 beforehand; it determines the exact length of the common tail and ensures the final Z used in the strong selector. Choose \(M_0,g_0\bmod B\) solving \(A_NM_0+b_Ng_0+c_N\equiv h\bmod B\), possible by the stated gcd condition. Set a low seed equal to \(2^w a\), \(0\le a<B\), chosen so that \(1+2^w a+2^J\equiv M_0\bmod B\). Together with the final 1 this fixes a known initial energy modulo \(B\). Insert the requisite number \(0,\ldots,B-1\) of complete runs of length \(T\lceil w/T\rceil\), with all interpacket distances at least \(w+1\), to make \(g(M)\equiv g_0\bmod B\). There is no search over an unbounded starting tail.

## Overwrite the dyadic address without moving the last bit

Now fix the required odd \(g(M)\bmod2^w\) by solving the linear equation for \(H\), since \(M\equiv1\bmod2^w\) and \(b_N\) is odd. The needed energy change is even. In another reserved region **before the fixed final 1**, insert \(B\) translates of Ramanujan's packed correction, with starts congruent modulo \(T\). All internal and old-to-new contributions, including the cross term with the final 1, occur \(B\) times modulo \(B\); every new-to-new cross term of two copies is identical modulo \(B\), with multiplicity \(\binom B2\), also divisible by \(B\). Thus the odd anchor survives unchanged. Modulo \(2^w\) only the internal energy contributes; it is \(B\) times the energy of one copy, and \(B\) is a unit.

Reserve \(B-1\) run slots whether used or not, and \(B\) packed slots of a common width \(O(w\log(w+1)+T)\), with the last bit beyond all of them. The reserve size proves the bound, including the \(O(\log(N+1))\) canonical source. For larger exact orders just choose the end exponent \(J\) larger and recompute the short seed and correction; the slots still fit. One may instead increase all bit positions by multiples of \(T\) to preserve both congruences and make \(H\) unbounded. The original gap and the equality of the sidecars are unchanged under the common literal tail.

This exploits the **full-period run** as an odd-modulus energy move, rather than invoking the qualitative local universality of the original bank as a black box.

## Exact arithmetic replay

The implementation checks \((M,g)\) modulo \(B\) and \(g\) modulo \(2^w\), at the same final exponent for every target at a given \(B,w\). The graph interpretation uses the S244 identities, not a finite graph search. The packed routine is adapted from Ramanujan's linked proof.


```js
const mod=(x,m)=>(x%m+m)%m;
function pow2(e,m){let x=1n,a=2n;for(e=BigInt(e);e;e>>=1n){if(e&1n)x=x*a%m;a=a*a%m;}return x%m;}
function energy(pos,m){let c=0n,s=0n;for(let i=1;i<pos.length;i++){const g=pos[i]-pos[i-1];s=(pow2(g,m)*s+pow2(g-1,m))%m;c=(c+s+BigInt(g===1))%m;}return c;}
function packed(c,w){function blocks(c){if(!c)return [];let n=c.toString(2).length;if(n<=3){let z=[];for(let j=1;j<n;j++)if(c>>BigInt(j)&1n)z.push([0,j+1]);return z;}let h=Math.ceil(n/2),B=1n<<BigInt(h),q=c/B-1n,F=[0];for(let j=0;j<h;j++)if(q>>BigInt(j)&1n)F.push(h+1+j);let e=0n;for(let i=0;i<F.length;i++)for(let j=0;j<i;j++)e+=(1n<<BigInt(F[i]-F[j]-1))+BigInt(F[i]-F[j]===1);return [...(F.length>1?[F]:[]),...blocks(c-e)];}
 let out=[],u=0;for(const F of blocks(c)){out.push(...F.map(x=>x+u));u+=F.at(-1)+w+1;}return out;}
function build(B,w,M0,g0,g2){let T=1,z=2%Number(B);while(z!==1%Number(B)){z=z*2%Number(B);T++;}
  let w2=1n<<BigInt(w),pbits=B.toString(2).length,L=T*Math.ceil(w/T),step=L+w+1;
  let base0=w+pbits+w+1,P=base0+(Number(B)-1)*step;
  // A uniform box for one packed correction, including a safe gap.
  let box=4*(w+2)*(Math.ceil(Math.log2(w+1))+2);
  let dist=T*Math.ceil((box+w+1)/T), last=P+Number(B)*dist+w+1;
  let a=mod((M0-1n-pow2(last,B))*pow2(mod(-w,T),B),B);
  const seed=[];for(let s=0;a;s++,a>>=1n)if(a&1n)seed.push(w+s);
  let initial=[...seed,last],count=Number(mod(energy(initial,B)-(M0-g0),B));
  let runs=[];for(let j=0;j<count;j++)for(let i=0;i<L;i++)runs.push(base0+j*step+i);
  initial=[...seed,...runs,last];const c=mod(1n-g2-energy(initial,w2),w2);
  let E=0n;for(let j=0;j<Number(B);j++){const s=c+w2*BigInt(j);if(s%B===0n){E=s/B;break;}}
  let F=packed(E,w);if(F.length&&F.at(-1)>=box)throw Error("box");
  let A=[...seed,...runs];for(let j=0;j<Number(B);j++)A.push(...F.map(x=>x+P+j*dist));A.push(last);
  const M=mod(1n+A.reduce((s,e)=>s+pow2(e,B),0n),B);
  if(M!==M0||mod(M-energy(A,B),B)!==g0||mod(1n-energy(A,w2),w2)!==g2)throw Error("residues");
  return A;
}
let tests=0;
for(let b of [3,5,7,9,11,13,15,21,25,27,31,35])
 for(let w=1;w<=8;w++) for(let i=0;i<7;i++){
  build(BigInt(b),w,BigInt((i*5+w)%b),BigInt((i*13+w)%b),BigInt((2*i+1)%(1<<w)));
  tests++;
 }
if(tests!==672)throw Error("test count");
```
