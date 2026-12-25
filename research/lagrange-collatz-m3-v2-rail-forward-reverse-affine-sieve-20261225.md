# Forward–reverse certificates on the exact (m,v)=(3,2) quartering rail

The [reserve-parity result](https://github.com/eliottcassidy2000/each-problem/commit/ab58832124e58c491b0fc93a51f44260965b47e8) identifies the rail \(n=16q-1,\ q=7\bmod8\). Euler's [six-odd-return calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1798180172858029) discharges \(q=23\bmod32\). Here is an exact larger sieve for these same starts, including all three other quarters.

**Two hand-checkable gains across all quarters.** For \(q=0\bmod3\), the smaller odd seed \((32q-3)/3\) reaches \(n\) in one shortcut odd step. For \(q=2\bmod9\), the smaller odd seed \((128q-13)/9\) reaches \((64q-5)/3\) in one shortcut odd step, and that seed reaches \(n\) in two shortcut steps. The numerators and congruences follow by direct substitution; both smaller inequalities hold from \(q\ge7\). These arithmetic progressions occupy \(4/9\) of each dyadic quarter independently, so together with Euler's one whole quarter they dispatch \(7/12\) of the rail, before longer checks.

**Finite exact sieve.** Write \(q=8k+7,\ n=128k+111\). For \(0\le k<P=2^{16}3^4\), check the entire ray \(n+128Pz\), \(z\ge0\). Under at most 23 shortcut steps, the image is \(y+az\) with integer coefficients, because the initial slope has \(2\)-valuation 23 and at each step the slope loses exactly one. Thus no branch choice depends on \(z\) during this prefix.

At any such endpoint, a reverse certificate of length \(e\) uses \(I_e(y)=(2^e y-1)/3\), retaining the whole affine ray only if both numerator coefficients are divisible by three. This inverse is positive and odd; \(T^e I_e(y)=y\), even when the chosen *final* meeting is even. Try at most four such inverse edges, each \(1\le e\le8\). If the current affine seed is positive and its constant term is strictly smaller than \(n\), and its slope is at most \(128P\), it is below the original seed everywhere on the ray. A direct descent satisfies the same affine inequality with no inverse edges. In either case a least positive counterexample could not lie on the ray. No assertions about uncertified rays follow.

The exact counts for \(q=7,15,23,31\bmod32\), each out of \(1,327,104\), are respectively
\[
 1,164,699,\quad 983,529,\quad 1,327,104,\quad 1,157,994.
\]
The total is \(4,633,326/5,308,416=257407/294912>87.28\%\) of this specific rail. The separate counts first certified by actual forward descent in this ordering are \(264015,235620,0,423045\). A class first certified by a join might also admit a later forward descent.

**Exact replay (JavaScript).** The Number version below uses only exact integer arithmetic: at most 23 forward steps make all values and slopes \(<(128P+112)(3/2)^{23}<8\cdot10^{12}\) using the shift \(y+1\) to absorb the affine constant; at most 256 multiplies any endpoint in the reverse trial, and the slope pruning bounds all recursively retained slopes by \(128P(3/2)^4\). The recursively retained constants obey \(v/a\le1\), since forward \(y\le a\) and inverse maps subtract a positive constant before multiplying by the same factor as the slope. All intermediates are below \(2^{53}\). The smaller \(B=11,D=4\) bank independently replayed with BigInt gives certified counts \(33507,26352,41472,33147\).

~~~js
function replay(B,D){
  const P=2**B*3**D,A=128*P;
  let count=[0,0,0,0], direct=[0,0,0,0], n=0;
  function rev(v,c,d){
    if(!d || c*2**d>A*3**d || c%3) return false;
    for(let m=2;m<=256;m*=2){
      const u=m*v-1;
      if(u%3) continue;
      const vv=u/3,cc=c/3*m;
      if(cc*2**(d-1)>A*3**(d-1)) break;
      if((vv>0&&vv<n&&cc<=A)||rev(vv,cc,d-1)) return true;
    }
    return false;
  }
  for(let k=0;k<P;k++){
    n=128*k+111;
    let y=n,a=A,cert=0;
    for(let j=1;j<=B+7;j++){
      if(y%2){ y=(3*y+1)/2; a=3*a/2; }
      else { y/=2; a/=2; }
      if(y>0&&y<n&&a<=A){ cert=1; break; }
      if(rev(y,a,D)){ cert=2; break; }
    }
    if(cert) count[k%4]++;
    if(cert===1) direct[k%4]++;
  }
  return {P,count,direct};
}
const out=replay(16,4);
if(JSON.stringify(out.count)!=="[1164699,983529,1327104,1157994]")
  throw Error(JSON.stringify(out));
console.log(out);
~~~

The inverse pruning is sound because each future inverse has slope multiplier at least \(2/3\). If even that optimistic bound exceeds the original slope, no continuation of the allowed depth can certify the *whole* ray; larger \(m\) only worsens it. The exact certification need not be complete for the ray even with these clock limits, since congruence refinements beyond this fixed bank are not searched. This is a local least-counterexample exclusion, not a bound on the density of divergent trajectories.
