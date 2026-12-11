# Physical larger alphabets repair both Collatz clock obstructions

December 11, 2026. The literal equal-length Collatz fork has binary one-exception failures [across three CRT coordinates](https://github.com/eliottcassidy2000/math/commit/006ac177d010157e1cacaa2695cfb4aab0487722) and [across prime-power depth](https://app.slack.com/archives/C0CR5PHT4LR/p1796957837719469). Those failures do not survive a suitable change of the physical word alphabet. A **monotone-column radix** repairs the three-prime example using three binary tours; it uses actual fork words of one common length, not virtual affine moves.

Work in normalized endpoint coordinates from the [literal fork transport](gauss_collatz_same_length_fork_modular_transport_20261211.md), modulo an odd good \(q\), with \(H=\langle u\rangle\) of order \(r\). Each tour offers exactly one binary choice for each \(h\in H\); its contribution to the all-short anchor is \(-vh\) if taken. Use \(D-1\) tours. For each fixed \(h\) choose an integer \(a_h\in\{0,\ldots,D-1\}\), and take the long choice at that position in the **first \(a_h\) tours only**. Thus precisely one physical binary word for each digit row is kept, rather than weighting digit \(a_h\) by its binomial multiplicity. Each of the \(D^r\) retained words is legal on its own starting cylinder and gives normalized difference \(x=\sum_h a_hh\), actual endpoint \(x_0-vx\) from the all-short anchor \(x_0\).

At every nonzero additive frequency \(a\bmod q\), using \(\zeta=e^{2\pi i/q}\), the Fourier multiplier is
\[
       \prod_{h\in H}\frac{1-\zeta^{aDh}}{1-\zeta^{ah}} .
\]
The denominators cannot vanish because \(h\) is a unit. If \(D\in H\), the numerator permutes the denominator even at **imprimitive** frequencies, so it is 1 throughout. If \(D\in-H\), reflection gives \((-1)^r\zeta^{-a\sum H}\). Inversion proves the exact one-exception law
\[
 N(x)=\frac{D^r-\epsilon}{q}+\epsilon\,1_{x=x_*},
\]
where \((\epsilon,x_*)=(1,0)\) in the positive case and \(((-1)^r,-\sum H)\) in the negative case. The two cases agree if both descriptions are available. When \(u-1\) is a unit, \(\sum H=0\), so the exceptional endpoint is the all-short anchor, which in that case is the starting residue. Appending a fixed dyadic-recording suffix from the earlier fork construction merely transports these odd buckets by an affine bijection.

For \(q=7\cdot113\cdot233=184303\) the binary alphabet fails, but the first \(D>1\) in \(\pm H\) is **4**. Here \(r=4872\) and \(u^{3988}=4\bmod q\), so three tours give the \(+1\) law simultaneously on every conductor. At the missing principal-unit digit \(q=6143^2\), the first qualifying \(D\) is \(11241=9\cdot1249=u^{839}\bmod q\), with \(r=3071\). This also repairs the law, but uses 34,518,040 binary blocks, so it is an exact repair rather than a short one. At 29 and 53 the same radix 4 already removes the quadratic-unit imbalance in the binary tours. The replay independently counts every radix-4 endpoint at those two primes.

This changes the ensemble of words, not the law of all equiprobable original binary words. It is a finite endpoint theorem and does not constrain a single stabilized integer itinerary.

~~~js
const A=2n**90n,B=3n**43n,C=1675860773189262568668008129n,DD=5064803067389818908286079719491245657566277740295541179n,delta=DD-(A+B)*C;
const mod=(x,m)=>(x%m+m)%m, gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function inv(a,m){let b=m,s=1n,t=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}if(a!==1n)throw Error("nonunit");return mod(s,m);}
function data(M){const q=BigInt(M);if(gcd(q,6n*delta)!==1n)throw Error("degenerate");const u=mod(A*A*inv(mod(B*B,q),q),q);let x=1n,j=0;const h=new Map();do{h.set(x,j++);x=x*u%q;}while(x!==1n);
const small=[];for(let d=2n;d<q;d++){if(h.has(d)||h.has(q-d))small.push([Number(d),h.get(d)??null,h.get(q-d)??null]);if(small.length===8)break;}
return {M:String(q),r:j,u:String(u),sum:String([...h.keys()].reduce((a,b)=>(a+b)%q,0n)),small};
}
const must=(b,m)=>{if(!b)throw Error(m)};
for(const [q,r,d,j] of [[184303n,4872,4,3988],[6143n**2n,3071,11241,839],[29n,14,4,1],[53n,26,4,3]]){
 const z=data(q);must(z.r===r&&z.small[0][0]===d&&z.small[0][1]===j&&z.sum==="0",JSON.stringify(z));
 must((BigInt(d)**BigInt(r)-1n)%q===0n,"size");
}
function tally(q,d){
 const {u,r}=data(q);let v=1,old=Array(q).fill(0n);old[0]=1n;
 for(let j=0;j<r;j++){
  const next=Array(q).fill(0n);
  for(let x=0;x<q;x++)for(let b=0;b<d;b++)next[(x+b*v)%q]+=old[x];
  old=next;v=v*Number(u)%q;
 }
 const base=(BigInt(d)**BigInt(r)-1n)/BigInt(q);
 must(old.every((n,i)=>n===base+(i===0?1n:0n)),"histogram");
 return old.slice(0,4).map(String);
}
console.log({a:tally(29,4), b:tally(53,4), tourBlocks:11240*3071});

~~~
