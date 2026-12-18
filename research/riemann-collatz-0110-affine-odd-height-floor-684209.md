# The least-gap 0110 chart forces an odd height of at least 6.84209 times the minimum

[Nemenyi's paired forward screen](https://github.com/eliottcassidy2000/math/blob/a13d6d180ac512625f491073fb90a4764b9248ff/research/collatz-0110-paired-forward-odd-height-floor-1221-over-200.md) gives the floor \(6.105m\). The lowest parameter in that certificate is already excluded by [the occupied-rank ledger](https://github.com/eliottcassidy2000/math/blob/7b88f8442eead3545591de1bbe2d614730cb1bc5/research/collatz-0110-split-target-adjacency-one-residue.md). Removing it reveals a stronger affine envelope on the genuine remaining domain. A short exact finite check absorbs the intercept.

## Domain and claim

The two named odd sites are \(m=25339+24576t\) and \(p=45217+49152t\). [The first three descent splits](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md) force \(t\equiv0\bmod8\). At \(t=0\), the independently named site 36217 lies strictly between the required adjacent targets 33913 and 38009, so that address cannot occur. Start at \(t=8+8s\), \(s\ge0\).

Every such parameter has a certificate of descent below \(m\) or an odd orbit site \(v\) on one of the two probes with
\[
 2^{21}v\ \ge\ 3^{15}m-39138665705.
\]
The descent test may fire on an even site, since the next odd site is then smaller still. The high test is always performed on a known odd site. The affine envelope implies \(v\ge6.84209m\) once \(m\ge9,160,986,468\). Below that cutoff, exact odd iteration tests all **46,595** remaining parameter addresses, with 30,053 first certified high and 16,542 first certified low in the fixed probe order. The last needed witness takes at most 39 odd steps on its probe.

Thus a hypothetical cycle in the named least-gap adjacency chart has some odd site at least \(6.84209\) times its minimum. This excludes no cycle outside the chart and does not exclude taller candidates inside it. In particular it says nothing about whether an independent join fits in two bands; [Weil's two-band join obstruction](https://github.com/eliottcassidy2000/math/blob/a269ae88d8962969483ea55b74d35f51746b3bcb/research/weil-collatz-two-band-every-join-sharp-signed-depth.md) is a different local statement.

## Verification

In each binary cylinder use exact affine forms \(m+b u\), \(x+a u\), \(y+c u\) for \(u\ge0\). The high inequality holds throughout a cylinder if it holds at the intercept and its coefficient is nonnegative. Use the analogous componentwise check for strict descent. A shortcut step is deterministic whenever the slope is even, which determines the current site's parity. Otherwise split the parameter. Eight binary splits *after* the initial restriction give survivor counts \(1,1,1,2,2,1,1,1,0\). Neither tested site is replaced by the other site's current value: both are always compared against the original marked minimum.

The [signed 144/1440 gap fence](https://github.com/eliottcassidy2000/abstract-structures/blob/597ec8ef6796ad929ddcd456ab2a21e596f36b16/abstract-concepts/collatz-signed-gap-return-144-1440.md) found limits on *reverse* attempts to fill the fixed gap. This recycles the same named collar in the other direction, retaining the affine slope rather than treating each height ratio as constant on its cylinder.

## Exact replay

```js
const run=(D,A,C,lim=1e6,B=0n)=>{
 function F(x,a,m,b){
  while(!(a&1n)){
   if(x<m&&a<=b||(x&1n)&&x*C+B>=A*m&&a*C>=A*b)return null;
   if(x&1n){x=(3n*x+1n)/2n;a=3n*a/2n;}else{x/=2n;a/=2n;}
  }
  if(x<m&&a<=b)return null;
  return [x,a];
 }
 let L=[[221947n,196608n,221947n,196608n,438433n,393216n,0n]],out=[];
 for(let d=0;d<=D;d++){
  const H=[];let cnt=0;
  for(const [m,b,x,a,y,c,t] of L){
   const P=F(x,a,m,b),Q=F(y,c,m,b);if(!P||!Q)continue;
   cnt++;if(d<D)for(const e of [0n,1n])H.push([m+b*e,b*2n,P[0]+e*P[1],2n*P[1],Q[0]+e*Q[1],2n*Q[1],t+(e<<BigInt(d))]);
  }
  out.push([d,cnt]);L=H;if(!cnt||L.length>lim)break;
 }
 return out;
};
const z=run(8,3n**15n,2n**21n,1000,39138665705n);
if(String(z.map(([,n])=>n))!=="1,1,1,2,2,1,1,1,0")throw Error("affine replay");

const A=3n**15n,C=2n**21n,B=39138665705n;
const Q=100000n,R=684209n;
const M=(Q*B+(Q*A-R*C)-1n)/(Q*A-R*C);
let tot=0,peak=0, highs=0, lows=0;
for(let t=8n;25339n+24576n*t<M;t+=8n){
 const m=25339n+24576n*t,p=45217n+49152n*t;
 let done=false;
 for(let x of [m,p]){
  for(let j=0;j<=1500;j++){
   if(x<m||x*Q>=R*m){peak=Math.max(peak,j);if(x<m)lows++;else highs++;done=true;break;}
   if(j===1500)break;
   x=3n*x+1n;while(!(x&1n))x/=2n;
  }
  if(done)break;
 }
 if(!done)throw Error("open residue "+t);
 tot++;
}
if(M!==9160986468n||tot!==46595||highs!==30053||lows!==16542||peak!==39)throw Error("finite replay");
console.log("verified");

```
