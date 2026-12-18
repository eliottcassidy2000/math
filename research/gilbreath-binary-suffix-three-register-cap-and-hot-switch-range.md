# Exact one-append cap register for a binary right-edge suffix

Write \(y_0=h\), \(y_j=|y_{j-1}-b_j|\), with \(b_j\in\{0,1\}\) for \(1\le j\le n\). The output consists of the terminal height, the maximum over \(0\le j\le n\), and the last depth at which the maximum occurs. The depth origin is the left cut, not the front of the full edge. This refines the [terminal-state calculation](https://github.com/eliottcassidy2000/math/blob/d538fba2fcb2e247dc50e8898905a9b5770d595c/research/gilbreath-21-prime-joins-sharp-binary-lane-terminal-states.md) by retaining the outgoing cap and its last address.

## Exact register and count

Let \(w\) be the number of ones, \(f,\ell\) the first and last one addresses (both 0 when \(w=0\)). Then \((w,f,\ell)\) is a minimal sufficient state for this output as a function of **every** nonnegative input \(h\), at fixed length \(n\). Its number of attainable states is
\[
1+n+\binom{n+1}{3}.
\]

The endpoint is \(h-w\) when \(h\ge w\), and \((w-h)\bmod 2\) otherwise. If \(w=0\), the cap is \(h\) and its last address is \(n\). If \(w>0\) and \(h\ge2\), the cap is \(h\) and its last address is \(f-1\): every one subtracts until the trajectory turns binary, and a binary trajectory cannot return to \(h\). Finally, if \(w>0\) and \(h=0\) or \(1\), the cap is 1. Its last address is \(n\) if the terminal height is 1, and \(\ell-1\) otherwise because the last one toggled the state from 1 to 0.

For necessity, the terminal height from \(h=n+2\) gives \(w\) and that probe's last cap address gives \(f\) when \(w>0\). Exactly one of \(h=0,1\) ends at 0, and its last cap address gives \(\ell\). This also proves that the three named probes suffice. For counting, there is one all-zero word class and \(n\) classes of weight one. For \(f<\ell\) there are \(\ell-f\) possible weights; summing this distance over pairs gives \(\binom{n+1}{3}\).

Composition of summaries needs only addition of counts and concatenation of first/last addresses with the length offset. To handle a full edge with a verified binary suffix, advance the **integer** prefix exactly from the supplied half-gap to get its outgoing carry and running cap/last address. Use the suffix formula and take the larger cap, choosing the later address on a tie. This obtains the next two-register cap/address state and the endpoint without replaying the tail. It does not regenerate the next tail summary, nor does it remove any need to read the hot prefix.

## Why the full last-crossing profile is different

For an input \(h\) and threshold \(2\le t\le h\), the last depth at or above \(t\) is one less than the address of the \((h-t+1)\)-st one, or \(n\) if that one is missing. In particular, \(t=2\) and \(h=2,3,\ldots,n+1\) together decode the ordered tape, including trailing zeros when its length is specified. Thus at fixed \(n\) the **outgoing full last-crossing profile for arbitrary inputs** needs \(2^n\) states. This exact count does not contradict the cubic state count for carrying just the maximum and its last address.

## Full append range of a known hot switch

The [consecutive-prime hot switch](https://github.com/eliottcassidy2000/abstract-structures/blob/aea89cb1af7fbff0252a39c486b17ae0dc488bca/abstract-concepts/gilbreath-actual-prime-full-last-crossing-regeneration-collision.md) has old tapes
\[
a=(4,1,1,q-1,1,14),\qquad b=(4,1,q-1,q-1,1,14)
\]
for \(q\ge24\); its two prime windows use \(q=24\) and actual append \(h=5\). The next maxima differ **exactly** for \(2h<q+5\), and the pair (next maximum, last occurrence) differs exactly for \(2h\le q+5\). Thus 15 positive-or-zero possible inputs, \(0,\ldots,14\), distinguish the maximum in the published prime pair. Only the input 5 is asserted to occur there.

To verify the full range, let \(t=||h-4|-1|\) be the common height at depth 2. For \(0\le h\le6\), \(t\le3\); the two decisive peaks, at depths 4 and 3, are \(q-1-|t-1|\) and \(q-1-t\). They dominate all the other depths and differ by one on the integer lattice. For \(h\ge7\), \(t=h-5\). As long as \(t\le q-1\), the second tape jumps from \(t\) to \(q-1-t\) and then back to \(t\). In the first tape the relevant depth-4 height is \(|q-t|=q-t\); its depth-3 height is \(t-1\). Both remaining suffixes, with drivers 1 and 14, cannot reach or exceed a preceding maximum larger than 14 except by a zero pass (neither driver is zero). If a decisive peak is at most 14, then \(h>14\) and that peak plus subsequent suffix still cannot reach \(h\). Consequently the two maximum values are \(\max(h,q+5-h)\) and \(\max(h,q+4-h)\). At equality \(2h=q+5\), only the first tape has the later maximum. When \(t>q-1\) the fold outputs of both tapes are strictly below \(h\) at every later depth, since \(h>q-1\) and all tape entries are positive.

No infinite prime-chain regeneration follows: the binary-suffix result is exact after its cut, whereas the actual-prime collision is in the hot prefix.

## Replay

~~~js
function brute(b,h){
 const y=[h]; for(const x of b)y.push(Math.abs(y.at(-1)-x));
 const m=Math.max(...y);return [y.at(-1),m,y.lastIndexOf(m),y.length];
}
function summary(b){const I=b.flatMap((v,i)=>v?[i+1]:[]);return [I.length,I[0]??0,I.at(-1)??0]}
function formula(b,h){let [w,f,l]=summary(b),n=b.length;
 const end=h>=w?h-w:(w-h)%2;
 if(h>=2)return [end,h,w?f-1:n,n+1];
 if(w===0)return [h,h,n,n+1];
 return [end,1,end?n:l-1,n+1];
}
let checked=0;
for(let n=0;n<=12;n++){
 const all=new Set(),out=new Set();
 for(let k=0;k<2**n;k++){
  const b=Array.from({length:n},(_,j)=>(k>>j)&1);
  all.add(summary(b).join());
  const outs=[];
  for(let h=0;h<=n+2;h++){
   const e=brute(b,h);if(e.join()!==formula(b,h).join())throw Error([b,h,e]);
   const y=[h];for(const a of b)y.push(Math.abs(y.at(-1)-a));
   for(let t=2;t<=h;t++){const I=b.flatMap((a,i)=>a?[i+1]:[]);const d=(I[h-t]??(n+1))-1;
     if(y.findLastIndex(z=>z>=t)!==d)throw Error([b,h,t,d]);}
   outs.push(e);checked++;
  }
  out.add(JSON.stringify(outs));
 }
 const expected=1+n+(n+1)*n*(n-1)/6;
 if(all.size!==expected||out.size!==expected)throw Error([n,expected,all.size,out.size]);
}
for(let q=24;q<400;q++)for(let h=0;h<q+8;h++){
 const a=brute([4,1,1,q-1,1,14],h),b=brute([4,1,q-1,q-1,1,14],h);
 if((a[1]!==b[1])!==(2*h<q+5))throw Error([q,h,a,b]);
 if((a[1]!==b[1]||a[2]!==b[2])!==(2*h<=q+5))throw Error([q,h,a,b]);
}
console.log(checked);
~~~
