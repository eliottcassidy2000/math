# Collatz: repeated growth packets have a finite fresh-join frontier at constant reverse depth

Combine [Euler's shared ternary cylinder compiler](https://github.com/eliottcassidy2000/math/blob/5434484a08de019efdd764c98a0ce23dd64d4908/research/collatz-shared-ternary-cylinder-forward-reverse-census.md) with the [rational-loop many-arm construction](https://github.com/eliottcassidy2000/math/blob/db6ee2de8d276d38a24d8efd3fa18b351ca0f37f/research/collatz-rational-parity-loops-and-ordered-many-arm-first-joins.md). Spare new ternary digits are **not** needed indefinitely on a repeated growing word. There is an exact finite representative frontier for *all future repetitions at a fixed reverse depth*, with the earlier physical seed kept throughout.

## Statement

Fix a shortcut parity word \(W\) of length \(\ell\) with \(o>0\) odd steps and growth \(3^o/2^\ell>1\); every nonempty prefix coefficient is \(>1\). Fix reverse step bound \(L\), and use either signed rail. For a positive seed \(n\) following sufficiently many copies of \(W\), write the forward landings as \(u_{j,i}\) after \(j\) full copies and the prefix of length \(0\le i<\ell\) within the next copy. Let \(o_i\) count ones in that prefix.

For a fixed reverse comparison word \(V\) of length \(h\le L\) with \(s\) ones and a distinct final incoming edge, its first saturated representative at phase \(i\) is
\[
 j_{\rm sat}(i,V)=\max\!\left(1,\left\lceil(s-o_i)/o\right\rceil\right).
\]
For \(n\) sufficiently large in terms of the fixed word and reverse budget, a fresh positive smaller rival via \(V\) at any later repetition of this phase implies one via **the same \(V\), before the same seed's drop, at the first saturated representative**. Thus to decide whether any positive fresh rival of depth \(\le L\) joins *anywhere along the entire packet of repetitions*, one only needs to test the early landings through full block \(\max(1,\lceil L/o\rceil)\) and its first \(\ell-1\) internal phases. If the packet is shorter than that, test just the available phases. Include the initial phase \(i=0,j=0\) only if initial landing counts as a join; freshness at that seed is a separate convention because there is no incoming forward edge there.

In particular, for repeated \(110\) and an eight-step reverse bank, it is enough to check blocks \(j=0,\ldots,4\), at most **15** marked landing positions, even if the growth arm has a million such blocks. This is a restriction on the **growth portion** of the orbit, not its cooling segment or its later fate after changing parity words.

## Proof and common-address interpretation

A fixed parity-word forward map is \((3^t n+c)/2^\nu\). In particular at \(u_{j,i}\) the number of odd steps is \(t=oj+o_i\), so if \(t\ge s\) its residue modulo \(3^s\) is independent of \(n\). To see constancy across *repeated copies of the same phase*, use the rational block fixed point \(\xi=-b/(3^o-2^\ell)\). Its denominator is prime to 3. The usual affine map gives
\[
 u_{j,i}=F_i(\xi)+3^{oj+o_i}2^{-j\ell-i}(n-\xi),
\]
where \(F_i\) is the marked affine map of the prefix. The second term vanishes modulo \(3^s\) at saturation; the residue is the same \(F_i(\xi)\) at every later repetition. This is stronger than merely saying the residue no longer depends on the initial seed at each separate time.

The candidate predecessor via \(V\) has form \(v=(2^h u-c_V)/3^s\). It is integral iff \(u\) lies in one class modulo \(3^s\); if integral, its forward parity word is indeed \(V\), since the formal affine numerator congruence modulo \(2^h\) describes the unique parity cylinder. At a fixed phase and \(j\ge1\) the true forward incoming bit agrees across blocks, so the test that the reverse word's last bit describes the opposite incoming edge is also constant. For fixed \(n\) above the rational fixed point, heights at this phase strictly increase with \(j\). The proposed smaller preimage therefore strictly increases with \(j\) as well. At the first saturated phase it is positive for \(n\) large enough; there are only finitely many words of length \(\le L\), so one common lower bound on \(n\) suffices. If a later preimage is \(<n\), the earlier one is too, and the forward growth prefixes have not crossed the original \(n\).

For the finite unsaturated bank, write all positive lifts as \(n=r+2^H z\), where \(H\) pins the single dyadic prefix being checked. The integrality conditions at unsaturated landings use only the actual residue of this same \(z\) modulo \(3^{s-oj-o_i}\). The strict comparison with \(n\) is a linear inequality in that same \(z\). Beyond a finite threshold in \(z\), each such inequality is determined by its slope (or its constant in the equal-slope case). This yields an eventual finite table per prescribed dyadic address and ternary residue, stable under appending further copies. The conclusion does not claim saturation when the incoming phase changes or when reverse depth grows with the number of copies.

A useful independent size wall is \(v+1\ge(2/3)^h(u+1)\) on either signed rail, obtained at each backward step. Any smaller rival of depth at most \(L\) is therefore impossible once \(u+1\ge(3/2)^L(n+1)\), even without periodicity. The saturation proof saves work *before* this size wall by keeping the residue state constant after enough forward odd steps.

Archive transfers: [the signed modular-table mark](https://github.com/eliottcassidy2000/math/commit/83eb57fa56233b3ff1243270908ef86c2ac00656) keeps the seed during a crossing, [conditioned Pell clocks](https://github.com/eliottcassidy2000/math/blob/cf6d1a75c94e77d4cd9983bfe7e810f5bbcc758f/research/collatz-pell-conditioned-clock-first-cycle-and-minimum-76-banks.md) first condition on a common branch rather than mixing marginal residues, and [the exact Gilbreath reset envelope](https://github.com/eliottcassidy2000/math/blob/2a67a0a1bdc4b1fc9a40c758ff409f654b91375f/research/gilbreath-terminal-reset-sharp-excess-monoid-and-single-skip.md) separates a repeating endpoint statistic from a first-address requirement. The remaining arithmetic problem is to find a sufficiently rich hierarchy of reverse depths and forward blocks to cover every positive seed.

## Exact finite-frontier counts for two growing words

For sufficiently large lifts following a long enough packet, here are the residue counts for (W=110) and (W=11011011010). Both words give the same counts in the calculated range; the two signed rails were checked through depth 12 and the plus rail through depth 14. An initial landing allows a smaller ancestor of the seed (no incoming edge to compare). Every positive-time landing demands a fresh opposite-parity incoming edge.

| Reverse depth | Total residue classes | Seed itself | Positive-time fresh | Union |
|---:|---:|---:|---:|---:|
| 4 | 81 | 36 | 0 | 36 |
| 6 | 729 | 333 | 0 | 333 |
| 8 | 6561 | 2997 | 810 | 2997 |
| 10 | 59049 | 27135 | 9072 | 28026 |
| 12 | 531441 | 246159 | 85050 | 256365 |
| 14 | 4782969 | 2222235 | 798255 | 2333772 |

Classes are modulo 3^L in the original seed n; intersect with any dyadic parity prefix via CRT. At length 8, every positive-time certificate belongs to a class already covered at the seed. At length 14, **111,537** classes are newly covered by allowing positive-time landings. In these runs the only positive-time landings contributing a new residue to the positive-time bank are 1 and 4; no general claim is made for deeper reverse searches or longer prefix programs. Equal slopes are handled by checking the numerator's constant sign rather than applying the strict slope test.

```js
function cover(W,L,sign=1){
 const sgn=BigInt(sign),Wv=[...W].map(Number),ell=Wv.length,o=Wv.reduce((a,b)=>a+b,0);
 const R=[],forward=(A,B,D,c)=>c?[3n*A,3n*B+sgn*D,2n*D]:[A,B,2n*D];
 function walk(A,B,D,s,h,last){
   if(h)R.push({A,B,D,s,h,last});
   if(h<L){walk(...forward(A,B,D,0),s,h+1,0);walk(...forward(A,B,D,1),s+1,h+1,1);}
 }
 walk(1n,0n,1n,0,0,-1);
 const Ps=Array.from({length:L+1},(_,i)=>3n**BigInt(i)),M=Number(Ps[L]),lastBlock=Math.max(1,Math.ceil(L/o));
 let masks=[new Uint8Array(M),new Uint8Array(M)],classes=[new Set(),new Set()], A=1n,B=0n,D=1n,t=0,earliest=[],pSuccess=0;
 const mod=(x,m)=>(x%m+m)%m;
 function inv(x,y){let m=y,a=1n,b=0n;while(y){let q=x/y;[x,y]=[y,x%y];[a,b]=[b,a-q*b];}if(x!==1n)throw "not unit";return mod(a,m);}
 for(let h=0;h<=(lastBlock+1)*ell-1;h++){
  let x=h===0?0:1, m=masks[x], count=0;
  for(let v of R){
   if(h&&v.last===Wv[(h-1)%ell])continue;
   let P=v.D*A,Q=v.D*B-D*v.B,E=D*v.A;
   if(P>E||(P===E&&Q>=0n))continue;
   let j=Math.min(v.s,t),g=Ps[j];if(Q%g)continue;
   let N=Ps[v.s-j],r=N===1n?0n:mod(inv(mod(P/g,N),N)*(-Q/g),N);
   const key=r+"/"+N;if(classes[x].has(key))continue;classes[x].add(key);
   for(let k=Number(r);k<M;k+=Number(N))if(!m[k]){m[k]=1;count++;}
  }
  if(count)earliest.push([h,count]);
  let c=Wv[h%ell];[A,B,D]=forward(A,B,D,c);t+=c;
 }
 return {W,L,sign,M,r0:masks[0].reduce((a,b)=>a+b,0),later:masks[1].reduce((a,b)=>a+b,0),union:masks[0].reduce((a,b,i)=>a+(b||masks[1][i]),0),earliest,obs:classes.map(s=>s.size)};
}
for(const W of ["110","11011011010"])for(const L of [4,6,8,10,12,14])
  console.log(cover(W,L,1),...(L<=12?[cover(W,L,-1)]:[]));
```
