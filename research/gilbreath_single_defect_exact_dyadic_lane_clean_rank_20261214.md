# One unit defect forces exact dyadic rail lanes

In the [top-two clean-cone guard](https://github.com/eliottcassidy2000/math/blob/db80fb892fba32f1efed2171878fc51f98715ac9/research/gilbreath_top_two_clean_pascal_rank_and_sharp_healing_20261214.md), put a single unit defect at top position \(j\) of the finite interval \([0,N]\), \(0\le j\le N\). This note gives the exact rank, every surviving rail assignment, and the top-two apex test. It concerns cleanliness of the cone, not the state of a cone after the first middle color.

For each \(L=2^k\le j\) define the lane \(i\equiv j-L\pmod{2L}\) on the top interval. It activates **all at once** when \(N\ge j+L\). The cone is clean if and only if the top rail bits are constant separately in each activated lane. This includes the exact activation boundaries, even for lanes with multiple sites from the outset. All sites outside the active lanes are unconstrained. The lanes are disjoint, being the sites at distinct exact dyadic valuations of \(i-j\).

If \(r_L=(j-L)\bmod 2L\) is the least nonnegative representative, the clean-constraint rank is
\[
R(N,j)=\sum_{\substack{L\ {\rm dyadic}\\ L\le j,\ j+L\le N}}\left\lfloor\frac{N-r_L}{2L}\right\rfloor.
\]
Thus exactly \(2^{N+1-R}\) of the rail words are clean. For fixed \(j\ge1\) the asymptotic rank density is \(1-1/Q\), where \(Q\) is the first power of two strictly greater than \(j\). At positions 7 and 8 it jumps from \(7/8\) to \(15/16\); on the same 64-site cone the exact ranks are 53 and 56, respectively. At \(j=0\) there is no constraint.

## Why every lane activates at one degree

For a pair of neighboring descendants at columns \(i,i+1\), let \(s=j-i-1\). The Pascal flags of both parents at depth \(t\) are 1 iff the binary bits of both \(s,s+1\) are submasks of \(t\), so \(0\le s<j\). If \(L=2^{v_2(s+1)}\), let \(D=2L\), write \(s+1=L+Db\), and write \(t+1=Dh\). Lucas's condition is exactly that \(b\) is a submask of \(h-1\); the last \(\log_2 D\) bits of \(t\) must all be 1 and the remaining requirement is on \(h-1\).

Set \(i_0=j-L=r_L+D\ell\) and \(Z=z^D\). The constraint \(z^i(1+z)^{t+1}\) on the top rails is
\[
z^{r_L}Z^{\ell-b}(1+Z)^h,\qquad 0\le b\le \ell .
\]
All its coefficients belong to the indicated lane, and the lane polynomial is divisible by \(1+Z\). Its degree in \(z\) is \(j-L+D(h-b)\), at least \(j+L\) since \(h-1\ge b\). At that **first** degree, \(h=b+1\) is available for every \(0\le b\le\ell\). Divide those polynomials by \(1+Z\). The quotients \(Z^{\ell-b}(1+Z)^b\) are linearly independent by their distinct lowest powers, and span all polynomials of degree at most \(\ell\). Thus the first activation already supplies the entire even-sum constraint space in the lane up through that degree, including lower-degree constraints that cancel leading terms. At each subsequent lane degree use \(b=0\) and raise \(h\); this adds the next leading term. Therefore at any horizon the lane span is precisely its full even-sum space when active, zero otherwise. Its annihilator is exactly the constant rails.

Equivalently, \(R\) counts the number of available lane positions minus one per active lane. On the infinite one-sided tape, each of the finitely many lanes is constant and the single remaining arithmetic progression \(i\equiv j\pmod Q\) carries arbitrary rails. This describes the exceptional clean assignments even though they have probability zero under independent fair rails for \(j\ge1\).

## The clean top-two apex needs a free Lucas address

Let \(Q_N\) be twice the greatest active \(L\), or 1 if no lane is active. The unclaimed addresses are exactly \(i\equiv j\pmod{Q_N}\). The apex vector \((1+z)^N\) has even coefficient sum in each active lane: \(N\ge j+L\ge2L\) makes it divisible by \(1+z^{2L}\). Hence the only possible source of a nonzero apex rail on the clean space is a Lucas address in the unclaimed class. Such an address occurs precisely if the low-bit word \(j\bmod Q_N\) is a submask of \(N\) (the least candidate is that low-bit word itself). If it occurs, exactly half the clean rails give the high apex, of exact height \(M-1\). Otherwise all give a low apex. The height claim uses the companion defect flag \(\binom Nj\bmod2\): if every lane has activated, the condition directly gives \(j\subseteq N\); if some are inactive then \(0\le N-j<Q_N\) and a carry to the next \(Q_N\)-block would make the new low word smaller than \(j\bmod Q_N\), inconsistent with the submask condition. Thus the high part never restores the forbidden top height \(M\).

## Archive dictionary and replay

[Curried Pascal boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) keeps the dependence on the stopping coordinate. [Root perspectives](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) predicts constant ambiguity on a connected comparison component; here every active lane has the full even-sum comparison space. [The odd-parity restart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-odd-parity-restart-interior-band.md) is a different dyadic clock, identifying the time of an actual color restart, not a rank jump. The proof uses no prime-gap assumptions.

The replay compares the formula to 6,903 direct binary eliminations and 90,114 direct four-color tape computations.

```js
console.log((() => {
function reduce(p,piv){while(p){const d=p.toString(2).length-1;if(!piv.has(d))return p;p^=piv.get(d);}return 0n;}
function term(i,b){let z=0n,k=b;while(true){z^=1n<<BigInt(i+k);if(k===0)return z;k=(k-1)&b;}}
function predicted(j,N){
 let r=0,Q=1;
 for(let L=1;L<=j&&j+L<=N;L*=2){
  Q=2*L;r+=Math.floor((N-((j-L)%Q))/Q);
 }
 return [r,((j%Q)&N)===(j%Q)];
}
function measured(j,N){
 let piv=new Map();
 for(let i=j-1;i>=0;i--)for(let t=0;i+t+1<=N;t++){
  const s=j-i-1,u=s|(s+1);if((t&u)!==u)continue;
  let p=reduce(term(i,t+1),piv);if(p)piv.set(p.toString(2).length-1,p);
 }
 return [piv.size,reduce(term(0,N),piv)!==0n];
}
let checks=0,direct=0;
for(let N=0;N<=116;N++)for(let j=0;j<=N;j++){
 const a=measured(j,N),b=predicted(j,N);if(a.join()!==b.join())throw Error([j,N,a,b].join());checks++;
 if(N>11)continue;
 let clean=0,hi=0;
 for(let w=0;w<(1<<(N+1));w++){
  let x=Array.from({length:N+1},(_,i)=>((w>>i)&1)?4-Number(i===j):Number(i===j));
  let ok=true;
  while(x.length>1&&ok){x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));ok=x.every(v=>v!==2);}
  if(ok){clean++;hi+=Number(x[0]===3);}
  direct++;
 }
 if(clean!==2**(N+1-b[0])||hi!==(b[1]?clean/2:0))throw Error("direct");
}
return {checks,direct,j7N63:predicted(7,63),j8N63:predicted(8,63)};
})());
```
