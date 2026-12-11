# Reflected Paley search with growing lie budgets

Extends [Euler's fixed-lie seminar argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797032976078099). For an odd finite field of size \(q\ge11\), the unknown is one of the \(N=(q+1)/2\) squared addresses \(A\), including zero. A permitted query chooses \(t\) and reads \(\chi(t^2-A)\). Zeros may be filled freely and adversarially; in addition the adversary may flip at most \(e\) nonzero signs. Queries may repeat and the next offset may depend on prior replies.

Let \(H_0(N,e)\) be the smallest integer \(H\) satisfying the binary sphere bound
\[
N\sum_{i=0}^e\binom Hi\le 2^H.
\]
Then the optimal worst-case depth lies in \([H_0,\,H_0+C(e+1)]\), with an absolute \(C\), uniformly in both parameters. In particular if \(1\le e=o(L)\), \(L=\log_2N\), it is
\[
L+e\log_2(L/e)+O(e+1).
\]
At \(q=131,e=1\) the adaptive optimum is **exactly ten probes**, including adversarial erasures. This is a local address decoder, not a Roth-density theorem.

## Exact second moment before restriction to squares

For real numbers \(c_A\), put \(Y(x)=\sum_A c_A\chi(x-A)\). On the full field,
\[
\sum_x Y(x)^2=q\sum_A c_A^2-\Big(\sum_A c_A\Big)^2.
\]
The autocorrelation is \(q-1\) on the diagonal and \(-1\) off it: in the latter case the affine substitution with \(A,B\) reduces to \(\sum_y\chi(y(y-1))=-1\), by counting solutions of \(v^2=y(y-1)\) as a split hyperbola. Squared offsets are a subset of cardinality \((q+1)/2\), so restriction, using nonnegativity of \(Y^2\), gives a squared offset with \(|Y(x)|\le\sqrt{2\sum c_A^2}\). This removes the field-size bias term in the balancing step, without requiring a bound for each elliptic pair.

## Weight recurrence and a small cleanup bank

Use the usual sphere potential for the [Rényi–Ulam liar game](https://cs.nyu.edu/~spencer/papers/yanjshalfliesubm.pdf#page=19). With \(h\) queries left a candidate requiring \(\ell\) lies so far has remaining budget \(k=e-\ell\), and contributes \(\sum_{j\le k}\binom hj\) to \(W\). Discard negative budgets. For an ordinary nonzero answer its successor weights sum to its current weight; the difference of its two possible weights, up to sign, is \(c_A=\binom{h-1}{k}\). At the erased address both successors use the weight with unchanged \(k\), giving an extra \(c_A\) to the sum and zero to the imbalance. There is at most one erasure per query. If \(B_h=\max_{0\le k\le e}\binom{h-1}k\), then \(\sum c_A^2\le B_h W\), and the worse child of the query chosen above has
\[
W'\le \tfrac12\big(W+\sqrt{2B_hW}+B_h\big).
\]
Write \(v_h=W/2^h\) and \(\beta_h=B_h/2^{h-1}\). The bound implies \(\sqrt{v_{h-1}}\le\sqrt{v_h}+\sqrt{\beta_h}\). Start at \(H_0\), where \(v_{H_0}\le1\). The sum of \(\sqrt{\beta_h}\) is \(O(e+1)\): for \(h-1\ge4e\) and \(h-1\ge1\) the binomial lower tail up to \(e\) is exponentially small in \(h\); the remaining \(O(e+1)\) terms are each at most one. (If \(e=0\), the series is geometric directly.) Thus at \(h=0\) only \(O((e+1)^2)\) addresses remain.

By [Gauss's robust distance law](./gauss_roth_reflected_paley_probe_bank_20261211.md) two distinct addresses give opposite nonzero signs with an absolute positive probability over a random offset \(t\), uniformly for all \(q\ge11\). Independent offsets give, with positive probability, a bank of \(O(e+\log M+1)\) queries separating every pair among \(M\) survivors in at least \(2e+1\) robust slots, by a binomial tail and a union bound. Use one such bank for the remaining \(M=O((e+1)^2)\) addresses; a common transcript is then impossible even if both addresses are granted a fresh \(e\) flips. This cost is \(O(e+1)\). For the lower bound fix one erasure-fill convention per candidate and simulate each chosen set of at most \(e\) response flips, charging flips of an erased sign as free. For any fixed candidate the different flip sets yield distinct transcripts, even with adaptive questions; pad to common depth if needed. Correctness makes the transcript sets disjoint across candidates. This proves the sphere bound. If \(e=o(L)\), then \(H_0\in[L,2L]\) for all sufficiently large \(L\), and the log of the binomial volume there is \(e\log_2(L/e)+O(e+1)\), giving the stated asymptotic.

## Exact one-lie test at 131

Nine bits cannot accommodate the 660 transcripts required by the bound. The finite search below gives a ten-query strategy and replays its whole tree. At each step two disjoint masks record candidates with minimum spent budget zero or one. For a plus answer the no-lie mask keeps nonnegative signs, and the one-lie mask keeps its nonnegative signs plus the zero-lie mask's negative nonzero signs; analogously for minus. In particular a zero sign is never charged a lie.

~~~js

function search(p,H){
 const N=(p+1)/2,chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<N;i++)chi[i*i%p]=1;
 const all=(1n<<BigInt(N))-1n, P=Array.from({length:N},(_,t)=>{let a=0n,b=0n,z=0n;for(let i=0;i<N;i++){const c=chi[(t*t-i*i+p*p)%p],v=1n<<BigInt(i);if(c>=0)a|=v;if(c<=0)b|=v;if(!c)z|=v;}return [a,b,z]});
 const cnt=Array.from({length:65536},(_,i)=>i?0:0);for(let i=1;i<cnt.length;i++)cnt[i]=cnt[i>>1]+(i&1);
 const pop=a=>{let x=0;while(a){x+=cnt[Number(a&65535n)];a>>=16n}return x};
 let calls=0,seen=new Map(),nodes=0;
 function go(a,b,h){
  calls++;
  if(pop(a|b)<=1)return true;
  if(!h||pop(a)*(h+1)+pop(b)>2**h)return false;
  const key=(a|(b<<BigInt(N)))<<5n|BigInt(h);
  if(seen.has(key))return seen.get(key)!==-1;
  let options=[];
  for(let t=0;t<P.length;t++){
    const [p,m,z]=P[t],c=a&p,d=a&m;
    const y=(b&p)|(a&(m^z)),w=(b&m)|(a&(p^z));
    const cp=pop(c)*h+pop(y),cm=pop(d)*h+pop(w),sz=Math.max(cp,cm);
    if(sz<=2**(h-1))options.push([sz,Math.min(cp,cm),t,c,y,d,w,cp>=cm]);
  }
  options.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);
  for(let [,,t,c,y,d,w,o] of options)if((o?go(c,y,h-1)&&go(d,w,h-1):go(d,w,h-1)&&go(c,y,h-1))){seen.set(key,t);return true;}
  seen.set(key,-1);return false;
 }
 const good=go(all,0n,H);
 let transcript=0;
 function verify(a,b,h){
   transcript++;
   if(pop(a|b)<=1)return;
   const key=(a|(b<<BigInt(N)))<<5n|BigInt(h),t=seen.get(key);
   if(!h||t===undefined||t<0)throw Error("invalid strategy");
   const [p,m,z]=P[t];verify(a&p,(b&p)|(a&(m^z)),h-1);verify(a&m,(b&m)|(a&(p^z)),h-1);
 }
 if(good)verify(all,0n,H);
 return {p,H,good,calls,states:seen.size,transcript};
}

const out=search(131,10);
if(!out.good || out.transcript!==1209 || 66*10<=2**9)throw Error(JSON.stringify(out));
console.log(out);
~~~
