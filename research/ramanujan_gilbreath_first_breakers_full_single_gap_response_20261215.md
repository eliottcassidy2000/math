# Exact one-gap response of the first two depth-161 breakers

The consecutive-prime cones ending at prime counts 5,418,139 and 5,418,143 have heights 6 and 8. [Their shared ancestry](https://github.com/eliottcassidy2000/math/blob/7cf6edc130f22916372da286f76cdc5c93357744/research/gilbreath_depth161_first_cap_breaks_share_one_gap_20261215.md) reaches the same 180 gap, between 93,685,439 and 93,685,619. Freeze all other gaps and replace this one by a nonnegative even integer x. This is a synthetic sensitivity experiment, not a replacement consecutive-prime tape.

* The first apex exceeds 4 exactly for x≥178.
* The second apex exceeds 6 exactly for x≥172.
* The original pair (6,8) occurs only at x=180. Lowering 180 to 178 increases the second apex to 12, while leaving the first at 6. Thus the binary breach verdicts are globally monotone along this one ray, although the exact heights are not.
* Beyond x=366 the first apex is identically 102, and beyond x=242 the second is identically 40 (in each case including the threshold).

The [companion-coordinate calculation](https://github.com/eliottcassidy2000/math/blob/35a6f004fc92e5d44eac33eaaddc3f50b56c8552/research/gilbreath_first_depth161_breaker_companion_controls_reverse_response.md) explains the local reversal. This note instead closes the full unbounded one-parameter comparison.

## Why a finite scan is exact

Store at every cone node an eventual affine formula (s,b,T), meaning the value is s*x+b for every x≥T. Leaves have slopes zero except the marked gap, with slope one. Subtract the child formulas, start at the larger of their thresholds, and if their slopes differ raise it to the ceiling of the unique possible sign crossing. Resolve the absolute value in the eventual direction. The resulting formula is exact on the entire retained ray by induction, regardless of how many folds changed sign below it.

Moreover the eventual slope always belongs to {0,1}, and its fold is XOR of the two parent slopes. Thus at depth D above the gap tape, a lone marked gap in column j has eventual slope one iff j is a binary submask of D, by Lucas. In the two cones here D=160 and j=8 or 4, both invisible. That explains why both responses become constant even though both track an ancestral gap. The plateaus and breach thresholds use exact magnitudes, not this slope argument alone.

## Replay (Node.js)

~~~js
const N=5418143,L=100000000,s=new Uint8Array(L>>1),p=[];
let c=1;
for(let n=3;n<L&&c<N;n+=2)if(!s[n>>1]){
  c++;if(c>N-210)p.push(n);
  if(n*n<L)for(let j=n*n;j<L;j+=2*n)s[j>>1]=1;
}
if(c!==N||p.at(-1)!==93688303)throw Error('prime rank');
const g=p.slice(1).map((x,i)=>x-p[i]), mark=p.indexOf(93685439);
if(g[mark]!==180)throw Error('gap');
const starts=[g.length-165,g.length-161];
function tail(start){
  const u=g.slice(start,start+161).map((v,j)=>j+start===mark?[1,0,0]:[0,v,0]);
  for(let h=160;h>0;h--)for(let j=0;j<h;j++){
    const [s,b,H]=u[j], [t,c,K]=u[j+1], a=s-t, d=b-c;
    let T=Math.max(H,K), sign=1;
    if(a){T=Math.max(T,Math.ceil(-d/a));sign=Math.sign(a);}
    else if(d<0) sign=-1;
    u[j]=[sign*a,sign*d,T];
  }
  return u[0];
}
const tails=starts.map(tail);
if(JSON.stringify(tails)!=='[[0,102,366],[0,40,242]]')throw Error('tails');
function apex(start){
  const u=g.slice(start,start+161);
  for(let d=160;d>0;d--)for(let j=0;j<d;j++)u[j]=Math.abs(u[j]-u[j+1]);
  return u[0];
}
const same=[];
for(let x=0;x<=366;x+=2){
  g[mark]=x;const [a,b]=starts.map(apex);
  if((a>4)!==(x>=178)||(b>6)!==(x>=172))throw Error('breach');
  if(a===6&&b===8)same.push(x);
  if(x===178&&b!==12)throw Error('reversal');
}
if(same.join()!=='180')throw Error('pair');
~~~

One variable does not certify a varying prime background: the [parity-preserving companion edit](https://github.com/eliottcassidy2000/each-problem/blob/6a3e204b5cfac7d1d91e4880085ee4707dcc8995/gilbreath/depth-161-cap-frontier-shared-gap-and-parity-preserving-edit.md) keeps x=180 yet changes both verdicts. The meaningful next envelope is joint in the gap and a companion, not a larger single-gap scan.
