# Permanent quantitative margin for the frozen pair witnesses

The [16 frozen two-flag witnesses](https://github.com/eliottcassidy2000/math/blob/492665aa62e7670a11557b009e04d1709a482e92/research/gilbreath-off-core-two-flag-minimal-census-and-permanence.md) start with marginal survivals \(u=v=1/2\) and joint survival \(w=1/2\). After any finite selection of later primes, their normalized excess obeys
\[
 4w/(u+v)^2>199/100,
 \qquad P_{\rm real}-P_{\rm bin}>(99/400)(u+v)^2.
\]
The second claim uses inclusion-exclusion, comparing actual clearance to that of two independent Bernoulli trials of equal survival \((u+v)/2\). The ratio close to two is for joint survival, not clearance.

For primes between 97 and 335 split the legal effects into A-only, B-only, and both. Multiply their full respective factors \(A=\prod(1-1/a)\), \(B=\prod(1-1/a)\), \(C=\prod a(a-2)/(a-1)^2\), with \(a\) the eligible residue count. An arbitrary subset leaves \(u/v\) in \([A,1/B]\) and its balancing factor \(4uv/(u+v)^2\) is at least \(4r/(1+r)^2\) with \(r=\min(A,B)\). The ratio \(w/(uv)\) is at least \(2C\) times the later clean-prime factor. For \(p>335\), \(a=p-11\); including all integer \(a-1\ge325\) bounds that factor below by the telescoping \(324/325\). The resulting rational certificate \(8Cr(324/325)/(1+r)^2\) is strictly above 1.99 in each case. The smallest certificate is about 1.9905943, not asserted to be the actual minimum.

\`\`\`js
const E=[0,30,62,99,137,167,215,245,275,305,335],W=[[15,63],[15,117],[15,147],[15,198],[15,228],[15,237],[63,120],[63,198],[63,228],[117,120],[117,228],[120,147],[120,237],[147,198],[198,237],[228,237]],P=[];
for(let p=2;p<=335;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
for(const [x,y] of W){
 let A=1n,Ad=1n,B=1n,Bd=1n,C=1n,Cd=1n;
 for(let p of P)if(p>97){
  const S=new Set(E.map(e=>e%p)),a=BigInt(p-S.size),u=!S.has(x%p),v=!S.has(y%p);
  if(u&&!v){A*=a-1n;Ad*=a;}if(v&&!u){B*=a-1n;Bd*=a;}
  if(u&&v){C*=a*(a-2n);Cd*=(a-1n)**2n;}
 }
 let [r,s]=A*Bd<B*Ad?[A,Ad]:[B,Bd];
 if(100n*8n*C*324n*r*s<=199n*Cd*325n*(r+s)**2n)throw Error("margin");
}
\`\`\`

This holds for the originally frozen reads at 97, not flags re-read after the tail. It is a conditional wheel calculation only.
